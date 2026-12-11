"""Exact reduced kinetic models for a deliberately synthetic QuantumBio pilot.

No constants in this module are fitted to a protein. Time is dimensionless unless
the caller explicitly supplies rates in a declared physical time unit. Yields
are conditional on the stated initially prepared radical-pair population; they
are not absolute photon quantum yields or magnetic-field responses.

Model 1: C <-> D (forward f, backward b), C -> R (r), D -> P (s).
Model 2: closed <-> open (a, b), reaction only from open (p), and an
equal competing recombination rate (r) from both gate states.

The formulas here follow directly from integration of these linear master
equations. They are our algebraic derivations, not copied protein parameters.
The related physical context is described by:
  Wong et al. (2021), https://doi.org/10.1098/rsif.2021.0601
  Ilott et al. (2025), https://doi.org/10.1063/5.0278806
  Luo et al. (2026), https://doi.org/10.1021/jacs.6c09345
These papers do NOT establish that this simplified network is a quantitative
model of a particular Cry4 protein. In particular, a deprotonated or tyrosyl
product can remain a spin-active radical pair; its treatment as a sink here is
an explicit coarse-graining assumption.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
from typing import Callable

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm


def _nonnegative_finite(**values: float) -> None:
    for name, value in values.items():
        if not np.isfinite(value) or value < 0:
            raise ValueError(f"{name} must be finite and nonnegative")


@dataclass(frozen=True)
class ChainRates:
    """C->D=f, D->C=b, C->R=r, D->P=s, all in the same inverse-time unit."""

    f: float
    b: float
    r: float
    s: float

    def __post_init__(self) -> None:
        _nonnegative_finite(**asdict(self))

    def array(self) -> np.ndarray:
        return np.array([self.f, self.b, self.r, self.s], dtype=float)

    def scaled(self, factor: float) -> "ChainRates":
        if not np.isfinite(factor) or factor <= 0:
            raise ValueError("Scale factor must be positive and finite")
        return ChainRates(*(self.array() * factor))


def chain_combinations(k: ChainRates) -> dict[str, float]:
    """Three combinations identified by an ideal calibrated complete P(t)."""
    return {
        "numerator_N": k.f * k.s,
        "decay_sum_A": k.f + k.b + k.r + k.s,
        "determinant_Delta": k.f * k.s + k.r * k.b + k.r * k.s,
    }


def chain_yield(k: ChainRates) -> float:
    """P(infinity) for C(0)=1 and a network with eventual absorption."""
    denominator = chain_combinations(k)["determinant_Delta"]
    if denominator <= 0:
        raise ValueError("Network has no unique eventual-absorption formula")
    return k.f * k.s / denominator


def chain_mean_survival_time(k: ChainRates) -> float:
    """Integral_0^infinity [C(t)+D(t)]dt, given C(0)=1."""
    denominator = chain_combinations(k)["determinant_Delta"]
    if denominator <= 0:
        raise ValueError("Network has no unique eventual-absorption formula")
    return (k.f + k.b + k.s) / denominator


def chain_generator(k: ChainRates) -> np.ndarray:
    """Column-vector generator in state order C, D, P, R."""
    return np.array(
        [
            [-k.f - k.r, k.b, 0.0, 0.0],
            [k.f, -k.b - k.s, 0.0, 0.0],
            [0.0, k.s, 0.0, 0.0],
            [k.r, 0.0, 0.0, 0.0],
        ]
    )


def _times(times: np.ndarray) -> np.ndarray:
    t = np.asarray(times, dtype=float)
    if t.ndim != 1 or len(t) == 0 or not np.all(np.isfinite(t)) or np.any(t < 0):
        raise ValueError("times must be a nonempty finite nonnegative 1D array")
    return t


def linear_trajectory(
    generator: np.ndarray, initial: np.ndarray, times: np.ndarray
) -> np.ndarray:
    """Independent-of-ODE exact matrix-exponential solution, one row per time."""
    populations = []
    for time in _times(times):
        # Each time is measured from the same starting population.
        state_at_time = expm(generator * time) @ initial
        populations.append(state_at_time)
    return np.vstack(populations)


def chain_trajectory(k: ChainRates, times: np.ndarray) -> np.ndarray:
    return linear_trajectory(chain_generator(k), np.array([1.0, 0.0, 0.0, 0.0]), times)


def chain_product_curve(k: ChainRates, times: np.ndarray) -> np.ndarray:
    """P(t) via its closed two-exponential form; no ODE or matrix exponential.

    Laplace[P](z) = N/[z*(z^2 + A*z + Delta)]. Consequently P(t) alone
    contains at most three independent kinetic combinations, not four rates.
    """
    t = _times(times)
    c = chain_combinations(k)
    N, A, delta = c["numerator_N"], c["decay_sum_A"], c["determinant_Delta"]
    if delta <= 0:
        raise ValueError("Network has no unique eventual-absorption formula")
    discriminant = max(A * A - 4 * delta, 0.0)
    root = np.sqrt(discriminant)
    # The rationalized slow root avoids subtracting nearly equal values.
    # A relative repeated-root criterion preserves arbitrary time-unit changes;
    # an absolute threshold would incorrectly merge roots for very slow rates.
    slow, fast = 2 * delta / (A + root), (A + root) / 2
    if root <= 1e-8 * A:
        return (N / delta) * (1.0 - np.exp(-A * t / 2) * (1.0 + A * t / 2))
    return (N / delta) * (
        1.0 - (fast * np.exp(-slow * t) - slow * np.exp(-fast * t)) / root
    )


def ode_trajectory(
    generator: np.ndarray, initial: np.ndarray, times: np.ndarray
) -> np.ndarray:
    """Independent adaptive Radau integration for verification, not label generation."""
    t = _times(times)
    if np.any(np.diff(t) <= 0):
        raise ValueError("ODE times must be strictly increasing")
    if t[-1] == 0:
        return np.asarray(initial)[None, :]
    result = solve_ivp(
        lambda _t, y: generator @ y,
        (0.0, float(t[-1])),
        initial,
        method="Radau",
        t_eval=t,
        jac=generator,
        rtol=1e-10,
        atol=1e-12,
    )
    if not result.success:
        raise RuntimeError(result.message)
    return result.y.T


@dataclass(frozen=True)
class GateRates:
    """Equilibrium open fraction f_open, switching rate q=a+b, product p, loss r.

    w_initial is the initially open fraction. None explicitly means an
    equilibrium initial mixture w=f_open. q=0 is a frozen ensemble; f_open
    then labels the limiting equilibrium fraction, not an ergodic occupancy.
    """

    f_open: float
    q: float
    p: float
    r: float
    w_initial: float | None = None

    def __post_init__(self) -> None:
        _nonnegative_finite(f_open=self.f_open, q=self.q, p=self.p, r=self.r)
        if self.f_open > 1 or self.r <= 0:
            raise ValueError("f_open must be <=1, and r must be positive")
        if self.w_initial is not None and (
            not np.isfinite(self.w_initial) or not 0 <= self.w_initial <= 1
        ):
            raise ValueError("w_initial must be in [0, 1]")

    @property
    def w(self) -> float:
        return self.f_open if self.w_initial is None else self.w_initial

    @property
    def opening(self) -> float:
        return self.f_open * self.q

    @property
    def closing(self) -> float:
        return (1 - self.f_open) * self.q


def gate_generator(k: GateRates) -> np.ndarray:
    """Column-vector generator in state order closed, open, P, R."""
    a, b = k.opening, k.closing
    return np.array(
        [
            [-a - k.r, b, 0.0, 0.0],
            [a, -b - k.p - k.r, 0.0, 0.0],
            [0.0, k.p, 0.0, 0.0],
            [k.r, k.r, 0.0, 0.0],
        ]
    )


def gate_initial(k: GateRates) -> np.ndarray:
    return np.array([1 - k.w, k.w, 0.0, 0.0])


def gate_yield(k: GateRates) -> float:
    """Exact product yield for general initial fraction w, with r>0."""
    denominator = k.q * (k.r + k.p * k.f_open) + k.r * (k.p + k.r)
    return k.p * (k.f_open * k.q + k.r * k.w) / denominator


def gate_fast_yield(k: GateRates) -> float:
    """Rapid-equilibration prediction using effective rate f_open*p."""
    return k.f_open * k.p / (k.r + k.f_open * k.p)


def gate_trajectory(k: GateRates, times: np.ndarray) -> np.ndarray:
    return linear_trajectory(gate_generator(k), gate_initial(k), times)


def gate_average_error(k: GateRates, relative_floor: float = 1e-8) -> dict:
    """Error of rapid averaging. Relative error is absent below the stated floor."""
    exact, average = gate_yield(k), gate_fast_yield(k)
    absolute = abs(average - exact)
    relative = absolute / exact if exact >= relative_floor else None
    return {
        "yield_exact": exact,
        "yield_fast_average": average,
        "absolute_error": absolute,
        "relative_error": relative,
        "relative_error_valid": relative is not None,
    }


def gate_required_q(
    f_open: float,
    p: float,
    r: float,
    relative_tolerance: float = 0.05,
    absolute_tolerance: float = 0.01,
) -> dict[str, float]:
    """Exact switching thresholds for an equilibrium initial ensemble, r>0.

    For f*p>0, (Phi_fast-Phi)/Phi = p*r*(1-f)/[(r+f*p)*(q+r)].
    No relative error is defined for f*p=0; both predictions are exactly zero
    for the equilibrium initial condition, so the returned thresholds are zero.
    """
    GateRates(f_open, 0.0, p, r)
    if relative_tolerance <= 0 or absolute_tolerance <= 0:
        raise ValueError("Tolerances must be positive")
    if f_open * p == 0:
        return {"q_for_relative": 0.0, "q_for_absolute": 0.0, "q_for_both": 0.0}
    K = r + f_open * p
    qrel = max(0.0, p * r * (1 - f_open) / (relative_tolerance * K) - r)
    qabs = max(
        0.0,
        (p * p * f_open * r * (1 - f_open) / (absolute_tolerance * K) - r * (p + r))
        / K,
    )
    return {
        "q_for_relative": qrel,
        "q_for_absolute": qabs,
        "q_for_both": max(qrel, qabs),
    }


def equal_product_curve_family(
    f: float, N: float = 6.0, A: float = 7.0, delta: float = 10.0, branch: int = -1
) -> ChainRates:
    """Construct rates with exactly the same P(t); reject nonphysical rates.

    s=N/f; r solves r^2-(A-f)r+(Delta-N)=0; b=A-f-s-r.
    Each valid f yields an identical calibrated product trace, but generally
    different C(t), D(t), R(t), and mean total radical-pair survival time.
    """
    if f <= 0 or branch not in (-1, 1):
        raise ValueError("Require f>0 and branch in {-1,+1}")
    disc = (A - f) ** 2 - 4 * (delta - N)
    if disc < 0:
        raise ValueError("No real rates for the requested combination")
    s = N / f
    r = (A - f + branch * np.sqrt(disc)) / 2
    b = A - f - s - r
    if b < 0 and b > -1e-12:
        b = 0.0
    return ChainRates(f=f, b=b, r=r, s=s)


def log_parameter_jacobian(
    function: Callable[[ChainRates], np.ndarray], rates: ChainRates, step: float = 1e-5
) -> np.ndarray:
    """Central finite difference with respect to log(f,b,r,s)."""
    x = np.log(rates.array())
    columns = []
    for index in range(4):
        plus, minus = x.copy(), x.copy()
        plus[index] += step
        minus[index] -= step
        columns.append(
            (
                np.atleast_1d(function(ChainRates(*np.exp(plus))))
                - np.atleast_1d(function(ChainRates(*np.exp(minus))))
            )
            / (2 * step)
        )
    return np.column_stack(columns)


def local_identifiability(
    function: Callable[[ChainRates], np.ndarray],
    rates: ChainRates,
    relative_rank_tolerance: float = 1e-7,
) -> dict:
    """Local numerical rank, not a claim of practical/noisy global identifiability."""
    jacobian = log_parameter_jacobian(function, rates)
    singular = np.linalg.svd(jacobian, compute_uv=False)
    threshold = singular[0] * relative_rank_tolerance if len(singular) else 0.0
    rank = int(np.sum(singular > threshold))
    return {
        "rank": rank,
        "singular_values": singular.tolist(),
        "jacobian": jacobian.tolist(),
        "rank_threshold": threshold,
        "parameterization": "natural logarithms of f,b,r,s",
        "condition_number_nonzero": float(singular[0] / singular[rank - 1])
        if rank
        else None,
        "caution": "Local noiseless model rank; not guaranteed experimental identifiability.",
    }
