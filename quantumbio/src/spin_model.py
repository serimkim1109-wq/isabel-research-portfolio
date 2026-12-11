"""Exact reduced radical-pair model; original implementation for QuantumBio.

THIS IS NOT A CRYPTOCHROME PARAMETERIZATION. It describes two electron spins
and two spin-1/2 nuclei. All pilot parameters are illustrative/synthetic.

Physical reference: Haberkorn, Molecular Physics 32 (1976) 1491-1493,
https://doi.org/10.1080/00268977600102851 . Software/method context:
RadicalPy, JCTC (2024), https://doi.org/10.1021/acs.jctc.4c00887 ;
MolSpin SSE, JCTC (2024), https://doi.org/10.1021/acs.jctc.4c00361 .
The code below is written from the displayed equations, not copied from those
packages. The independent ODE check lives in tests/test_spin_model.py.

Units: time microseconds; fields microtesla; a1,a2,j,d in MHz = cycles/us.
H is in angular-frequency units rad/us (hbar=1), with
 H = gamma_e B.(S1+S2) + 2pi*(a1 S1.I1 + a2 S2.I2
                          + j S1.S2 + d[S1.S2-3(S1.n)(S2.n)]).
For this exchange convention, j is the singlet-triplet splitting in MHz.
No nuclear Zeeman term, Delta-g, anisotropic hyperfine, molecular-motion
relaxation, hopping, proton chemistry, or photon excitation kinetics is added.
The dipolar expression defines d; it must not be confused with other D
conventions. All spin operators are dimensionless Pauli matrices / 2.

 d rho/dt = -i[H,rho] - 1/2 {K,rho}
 K = k_s P_s + k_t P_t + k_escape I.
Initial rho = P_s/4: electron singlet with unpolarized two-nucleus state.
Outputs are conditional on that initial radical-pair formation.

R=integral_0^infinity rho(t)dt solves A R + R A^dagger = -rho0,
A=-iH-K/2. A Sylvester solve is a factorized linear solve of the same
256-dimensional Liouvillian equation. An explicit Kronecker solve is provided
as an independent numerical path. No trajectory stepping is used for labels.
"""

from __future__ import annotations
from dataclasses import asdict, dataclass
from functools import lru_cache
import numpy as np
from scipy.linalg import expm, solve, solve_sylvester

GAMMA_E_RAD_PER_US_UT = 0.176085963023


@dataclass(frozen=True)
class SpinParameters:
    a1_mhz: float = 1.0
    a2_mhz: float = 0.5
    j_mhz: float = 0.0
    d_mhz: float = 0.0
    k_s_per_us: float = 1.0
    k_t_per_us: float = 0.1
    k_escape_per_us: float = 0.3

    def validate(self):
        if not all(np.isfinite(x) for x in asdict(self).values()):
            raise ValueError("All physical parameters must be finite.")
        if min(self.k_s_per_us, self.k_t_per_us, self.k_escape_per_us) < 0:
            raise ValueError("Loss rates must be nonnegative.")
        if min(self.k_s_per_us, self.k_t_per_us) + self.k_escape_per_us <= 0:
            raise ValueError("Both spin subspaces must have positive total loss.")


def _embed(op, site, nsites=4):
    result = np.ones((1, 1), complex)
    for i in range(nsites):
        result = np.kron(result, op if i == site else np.eye(2))
    return result


@lru_cache(maxsize=1)
def operators():
    pauli = (
        np.array([[0, 1], [1, 0]], complex) / 2,
        np.array([[0, -1j], [1j, 0]], complex) / 2,
        np.diag([0.5, -0.5]).astype(complex),
    )
    spins = tuple(tuple(_embed(p, i) for p in pauli) for i in range(4))
    ident = np.eye(16, dtype=complex)
    sdot = sum(spins[0][i] @ spins[1][i] for i in range(3))
    ps = 0.25 * ident - sdot
    pt = ident - ps
    h1 = sum(spins[0][i] @ spins[2][i] for i in range(3))
    h2 = sum(spins[1][i] @ spins[3][i] for i in range(3))
    return {
        "spins": spins,
        "I": ident,
        "Ps": ps,
        "Pt": pt,
        "rho0": ps / 4,
        "sdot": sdot,
        "hf1": h1,
        "hf2": h2,
    }


def generator(
    p: SpinParameters, field_ut: float | np.ndarray, dipolar_axis=(0.0, 0.0, 1.0)
):
    p.validate()
    o = operators()
    spins = o["spins"]
    b = np.asarray(field_ut, dtype=float)
    if b.ndim == 0:
        b = np.array([0.0, 0.0, float(b)])
    if b.shape != (3,) or not np.all(np.isfinite(b)):
        raise ValueError("Field must be a finite scalar or length-three vector.")
    n = np.asarray(dipolar_axis, float)
    if n.shape != (3,) or not np.all(np.isfinite(n)) or np.linalg.norm(n) == 0:
        raise ValueError("Dipolar axis must be a nonzero finite vector.")
    n = n / np.linalg.norm(n)
    z = sum(b[i] * (spins[0][i] + spins[1][i]) for i in range(3))
    h = GAMMA_E_RAD_PER_US_UT * z + 2 * np.pi * (
        p.a1_mhz * o["hf1"] + p.a2_mhz * o["hf2"] + p.j_mhz * o["sdot"]
    )
    if p.d_mhz:
        s1n = sum(n[i] * spins[0][i] for i in range(3))
        s2n = sum(n[i] * spins[1][i] for i in range(3))
        h = h + 2 * np.pi * p.d_mhz * (o["sdot"] - 3 * s1n @ s2n)
    k = p.k_s_per_us * o["Ps"] + p.k_t_per_us * o["Pt"] + p.k_escape_per_us * o["I"]
    return -1j * h - 0.5 * k


def integrated_density(
    p, field_ut, *, method="sylvester", dipolar_axis=(0.0, 0.0, 1.0)
):
    a = generator(p, field_ut, dipolar_axis)
    o = operators()
    if method == "sylvester":
        r = solve_sylvester(a, a.conj().T, -o["rho0"])
    elif method == "liouvillian":
        # Column-major vectorization: vec(A R + R A^dagger)
        # = [I kron A + A* kron I] vec(R).
        liouv = np.kron(o["I"], a) + np.kron(a.conj(), o["I"])
        r = solve(-liouv, o["rho0"].reshape(-1, order="F"), assume_a="gen").reshape(
            (16, 16), order="F"
        )
    else:
        raise ValueError("method must be sylvester or liouvillian")
    # Do not clip populations/yields: residual imaginary parts are diagnostics.
    return r


def _yields_from_r(r, p):
    o = operators()
    vals = np.array(
        [
            p.k_s_per_us * np.trace(o["Ps"] @ r),
            p.k_t_per_us * np.trace(o["Pt"] @ r),
            p.k_escape_per_us * np.trace(r),
        ]
    )
    if np.max(np.abs(vals.imag)) > 1e-8:
        raise ArithmeticError("Integrated yield has a non-negligible imaginary part.")
    return {
        "yield_singlet": float(vals[0].real),
        "yield_triplet": float(vals[1].real),
        "yield_escape": float(vals[2].real),
    }


def integrated_yields(p, field_ut, *, method="sylvester", dipolar_axis=(0.0, 0.0, 1.0)):
    r = integrated_density(p, field_ut, method=method, dipolar_axis=dipolar_axis)
    out = _yields_from_r(r, p)
    out["mean_survival_us"] = float(np.trace(r).real)
    out["mass_balance_error"] = float(
        sum(out[k] for k in ["yield_singlet", "yield_triplet", "yield_escape"]) - 1
    )
    return out


def finite_time_trace(p, field_ut, times_us, *, dipolar_axis=(0.0, 0.0, 1.0)):
    """Exact matrix-exponential conditional populations and cumulative yields."""
    times = np.asarray(times_us, float)
    if times.ndim != 1 or np.any(times < 0) or not np.all(np.isfinite(times)):
        raise ValueError("times_us must be finite nonnegative 1D values.")
    a = generator(p, field_ut, dipolar_axis)
    o = operators()
    r_inf = integrated_density(p, field_ut, dipolar_axis=dipolar_axis)
    rows = []
    for t in times:
        u = expm(a * t)
        rho = u @ o["rho0"] @ u.conj().T
        r_t = r_inf - u @ r_inf @ u.conj().T
        y = _yields_from_r(r_t, p)
        rows.append(
            dict(
                time_us=float(t),
                survival=float(np.trace(rho).real),
                singlet_population=float(np.trace(o["Ps"] @ rho).real),
                triplet_population=float(np.trace(o["Pt"] @ rho).real),
                **y,
            )
        )
    return rows


def no_mixing_escape(p):
    """Analytic baseline for an initially singlet state that never mixes."""
    return p.k_escape_per_us / (p.k_s_per_us + p.k_escape_per_us)


def statistical_mixture_escape(p):
    """A benchmark approximation, not a universally valid limit."""
    return p.k_escape_per_us / (
        0.25 * p.k_s_per_us + 0.75 * p.k_t_per_us + p.k_escape_per_us
    )
