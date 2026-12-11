"""Focused, reproducible terminal-Trp comparison. No kinetics or spin simulation.
Run: python analyze_terminal.py --source source/QuantumBio_Structure_Exploration --out analysis
Dependencies: numpy, scipy, pandas. Raw coordinates and mapping are never modified.
"""

from pathlib import Path
import argparse, json, hashlib, re, platform
from collections import defaultdict, deque
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from scipy.spatial.transform import Rotation

RINGS = {
    "TRP": "CG CD1 CD2 NE1 CE2 CE3 CZ2 CZ3 CH2".split(),
    "TYR": "CG CD1 CD2 CE1 CE2 CZ".split(),
    "FAD": "N1 C2 N3 C4 C4X N5 C5X C6 C7 C8 C9 C9A N10 C10".split(),
}
AA3 = "ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split()
AA1 = dict(zip(AA3, "ARNDCQEGHILKMFPSTWYV"))
RADII = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80, "MG": 1.73}
IDS = ["4GU5", "4K03", "6PU0", "3CVV", "1DNP", "6PTZ"]
PATHS = {
    "4GU5": [420, 397, 342, 394],
    "4K03": [420, 397, 342, 394],
    "6PU0": [395, 372, 318, 369],
    "3CVV": [407, 384, 330, 381],
    "1DNP": [382, 359, 306],
    "6PTZ": [395, 372, 318, 369],
}
PAIRS = [
    ("4GU5", "6PU0"),
    ("3CVV", "6PU0"),
    ("1DNP", "6PU0"),
    ("4GU5", "4K03"),
    ("6PTZ", "6PU0"),
]
NAMES = {
    "4GU5": "Fly cryptochrome",
    "4K03": "Fly cryptochrome, second entry",
    "6PU0": "Pigeon CRY4",
    "3CVV": "Fly (6-4) photolyase, DNA-bound",
    "1DNP": "E. coli photolyase",
    "6PTZ": "Pigeon CRY4 Y319D",
}


def sourcefile(src, pdb):
    p = src / f"data/structures/{pdb}.pdb"
    return p if p.exists() else Path(__file__).parent / f"new_inputs/{pdb}.pdb"


def fit(x, y):
    """Fit the rotation and translation that carry matched points in x onto y."""
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    center_x = x.mean(axis=0)
    center_y = y.mean(axis=0)
    covariance = (x - center_x).T @ (y - center_y)
    left, _, right_t = np.linalg.svd(covariance)

    # A protein and its mirror image must stay distinguishable.
    correction = np.eye(3)
    if np.linalg.det(left @ right_t) <= 0:
        correction[-1, -1] = -1
    rotation = left @ correction @ right_t
    translation = center_y - center_x @ rotation
    assert np.linalg.det(rotation) > 0.999999
    return rotation, translation


def rmsd(x, y):
    squared_distances = np.sum((x - y) ** 2, axis=1)
    return float(np.sqrt(np.mean(squared_distances)))


def angle(x, y):
    a = np.linalg.svd(x - x.mean(0))[2][-1]
    b = np.linalg.svd(y - y.mean(0))[2][-1]
    return float(np.degrees(np.arccos(np.clip(abs(a @ b), 0, 1))))


def dihedral(p):
    b0 = -(p[1] - p[0])
    b1 = p[2] - p[1]
    b2 = p[3] - p[2]
    b1 /= np.linalg.norm(b1)
    v = b0 - (b0 @ b1) * b1
    w = b2 - (b2 @ b1) * b1
    return float(np.degrees(np.arctan2(np.cross(b1, v) @ w, v @ w)))


def trimfit(x, y, cutoff):
    mask = np.ones(len(x), bool)
    for it in range(50):
        r, t = fit(x[mask], y[mask])
        nxt = mask & (np.linalg.norm(x @ r + t - y, axis=1) <= cutoff)
        if np.array_equal(mask, nxt):
            break
        if nxt.sum() < 20:
            raise ValueError("Too few core pairs")
        mask = nxt
    return *fit(x[mask], y[mask]), mask


def parse(p):
    lines = p.read_text().splitlines()
    groups = defaultdict(list)
    seen_model = False
    for line in lines:
        if line.startswith("MODEL"):
            if seen_model:
                break
            seen_model = True
        if line.startswith("ENDMDL"):
            break
        if line[:6] not in ("ATOM  ", "HETATM"):
            continue
        a = dict(
            record=line[:6].strip(),
            name=line[12:16].strip(),
            alt=line[16].strip(),
            resname=line[17:20].strip(),
            chain=line[21].strip(),
            num=int(line[22:26]),
            icode=line[26].strip(),
            xyz=np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])]),
            occ=float(line[54:60]),
            bf=float(line[60:66]),
            element=line[76:78].strip(),
        )
        if a["element"] in ("H", "D") or a["occ"] <= 0:
            continue
        groups[(a["chain"], a["num"], a["icode"], a["resname"])].append(a)
    selected = []
    altlog = []
    for key, atoms in groups.items():
        alts = sorted({a["alt"] for a in atoms if a["alt"]})
        pick = (
            max(
                alts,
                key=lambda v: (
                    np.mean([a["occ"] for a in atoms if a["alt"] == v]),
                    v == "A",
                    -ord(v),
                ),
            )
            if alts
            else ""
        )
        if alts:
            altlog.append(
                dict(residue=str(key), chosen_alt=pick, available=",".join(alts))
            )
        names = {}
        for a in atoms:
            if a["alt"] not in ("", pick):
                continue
            if a["name"] not in names or a["occ"] > names[a["name"]]["occ"]:
                names[a["name"]] = a
        selected.extend(names.values())
    rs = {}
    for a in selected:
        if a["chain"] == "A" and a["resname"] in AA1:
            k = AA1[a["resname"]] + str(a["num"]) + a["icode"]
            rs.setdefault(k, {})[a["name"]] = a
    resolution = float(
        next(l for l in lines if l.startswith("REMARK   2 RESOLUTION.")).split()[3]
    )
    return (
        selected,
        rs,
        resolution,
        altlog,
        [l.strip() for l in lines if l.startswith("SEQADV")],
    )


def coords(atoms, names):
    return np.array([atoms[n]["xyz"] for n in names])


def mesh(n):
    i = np.arange(n)
    z = 1 - 2 * (i + 0.5) / n
    phi = i * (np.pi * (3 - np.sqrt(5)))
    return np.column_stack(
        [np.sqrt(1 - z * z) * np.cos(phi), np.sqrt(1 - z * z) * np.sin(phi), z]
    )


def sasa(env, target, n=3840, rotation=None):
    """Return solvent-accessible area in square angstroms for each target atom."""
    centers = np.array([atom["xyz"] for atom in env])
    radii = np.array([RADII[atom["element"]] + 1.4 for atom in env])
    directions = mesh(n)
    if rotation is not None:
        directions = directions @ rotation

    areas = {}
    for atom in target:
        index = next(i for i, candidate in enumerate(env) if candidate is atom)
        radius = radii[index]
        points = centers[index] + radius * directions
        exposed = np.ones(n, dtype=bool)
        distances = np.linalg.norm(centers - centers[index], axis=1)
        neighbors = np.flatnonzero(
            (distances < radii + radius) & (np.arange(len(env)) != index)
        )
        for neighbor in neighbors:
            # A point stays exposed only if it clears every neighboring sphere.
            squared_distance = np.sum((points - centers[neighbor]) ** 2, axis=1)
            exposed &= squared_distance >= radii[neighbor] ** 2
        areas[atom["name"]] = float(exposed.mean() * 4 * np.pi * radius**2)
    return areas


def main(src, out):
    out.mkdir(parents=True, exist_ok=True)
    inventory = pd.read_csv(src / "results/structure_inventory.csv").set_index("pdb")
    audit = pd.read_csv(src / "results/alignment_residue_audit.csv")
    cache = {}
    manifests = []
    site_rows = []
    contact_rows = []
    graph_rows = []
    alt_rows = []
    for pdb in IDS:
        file = sourcefile(src, pdb)
        atoms, rs, resolution, altlog, seqadv = parse(file)
        fid = inventory.loc[pdb, "selected_fad"] if pdb in inventory.index else "A:501"
        fadchain, fadnum = fid.split(":")
        fad = {
            a["name"]: a
            for a in atoms
            if a["resname"] == "FAD"
            and a["chain"] == fadchain
            and a["num"] == int(fadnum)
        }
        fx = coords(fad, RINGS["FAD"])
        protein = [a for a in atoms if a["chain"] == "A" and a["resname"] in AA1]
        primary = protein + list(fad.values())
        deposited = [a for a in atoms if a["resname"] not in ("HOH", "WAT", "DOD")]
        assert all(a["element"] in RADII for a in deposited)
        nn = {"FAD": fx}
        for key, ats in rs.items():
            typ = next(iter(ats.values()))["resname"]
            if typ in ("TRP", "TYR") and all(n in ats for n in RINGS[typ]):
                nn[key] = coords(ats, RINGS[typ])
        cache[pdb] = (rs, fx, nn)
        manifests.append(
            dict(
                pdb=pdb,
                name=NAMES[pdb],
                chain="A",
                resolution_A=resolution,
                n_observed_residues=len(rs),
                n_primary_atoms=len(primary),
                n_deposited_nonwater_atoms=len(deposited),
                selected_fad=fid,
                sha256=hashlib.sha256(file.read_bytes()).hexdigest(),
                n_alt_residues=len(altlog),
                n_seqadv_records=len(seqadv),
                source=f"https://www.rcsb.org/structure/{pdb}",
                context="DNA/F0-bound; primary SASA removes those partners"
                if pdb == "3CVV"
                else (
                    "PHR WT/Y319D pair; crystal and assay conditions differ"
                    if pdb in ["6PU0", "6PTZ"]
                    else "Deposited construct; not an assay-matched variant"
                ),
            )
        )
        for row in altlog:
            alt_rows.append(dict(pdb=pdb, **row))
        for j, num in enumerate(PATHS[pdb]):
            key = "W" + str(num)
            ats = rs[key]
            rr = nn[key]
            s960 = sasa(primary, list(ats.values()), 960)
            s3840 = sasa(primary, list(ats.values()), 3840)
            sall = sasa(deposited, list(ats.values()), 3840)
            srot = sasa(
                primary,
                list(ats.values()),
                3840,
                Rotation.from_euler("xyz", [17, 29, 43], degrees=True).as_matrix(),
            )
            sring = lambda d: sum(d[n] for n in RINGS["TRP"])
            near = []
            for other, oa in rs.items():
                if other == key:
                    continue
                dist = float(cdist(rr, np.array([a["xyz"] for a in oa.values()])).min())
                if dist <= 4.0:
                    contact_rows.append(
                        dict(
                            pdb=pdb,
                            site="ABCD"[j],
                            target=key,
                            neighbor=other,
                            min_ring_to_heavy_A=dist,
                            neighbor_kind="charged" if other[0] in "DEKR" else "other",
                        )
                    )
                    near.append(other)
            site_rows.append(
                dict(
                    pdb=pdb,
                    site="ABCD"[j],
                    residue=key,
                    fad_proxy_A=float(
                        np.linalg.norm(
                            (fad["N5"]["xyz"] + fad["C4X"]["xyz"]) / 2
                            - ats["CG"]["xyz"]
                        )
                    ),
                    fad_centroid_A=float(np.linalg.norm(fx.mean(0) - rr.mean(0))),
                    preceding_ring_gap_A=float(
                        cdist(
                            fx if j == 0 else nn["W" + str(PATHS[pdb][j - 1])], rr
                        ).min()
                    ),
                    ring_SASA_A2=sring(s3840),
                    residue_SASA_A2=sum(s3840.values()),
                    ring_SASA_960_A2=sring(s960),
                    ring_SASA_deposited_A2=sring(sall),
                    ring_SASA_rotatedmesh_A2=sring(srot),
                    contacts_4A=len(near),
                    charged_contacts_4A=sum(n[0] in "DEKR" for n in near),
                    chi1_deg=dihedral(coords(ats, ["N", "CA", "CB", "CG"])),
                    chi2_deg=dihedral(coords(ats, ["CA", "CB", "CG", "CD1"])),
                    mean_ring_B_A2=np.mean([ats[n]["bf"] for n in RINGS["TRP"]]),
                    min_ring_occupancy=min(ats[n]["occ"] for n in RINGS["TRP"]),
                    missing_adjacent_author_residues=",".join(
                        str(n)
                        for n in range(num - 2, num + 3)
                        if not any(a["num"] == n for a in protein)
                    ),
                )
            )
        keys = list(nn)
        dd = {
            (a, b): float(cdist(nn[a], nn[b]).min())
            for a in keys
            for b in keys
            if a != b
        }
        for cutoff in [4.0, 5.0, 6.0, 8.0]:
            hops = {"FAD": 0}
            q = deque(["FAD"])
            while q:
                a = q.popleft()
                for b in keys:
                    if b != a and dd[a, b] <= cutoff and b not in hops:
                        hops[b] = hops[a] + 1
                        q.append(b)
            path = ["FAD"] + ["W" + str(n) for n in PATHS[pdb]]
            graph_rows.append(
                dict(
                    pdb=pdb,
                    cutoff_A=cutoff,
                    terminal=path[-1],
                    terminal_connected=path[-1] in hops,
                    shortest_hops=hops.get(path[-1], None),
                    annotated_route_all_edges=all(
                        dd[a, b] <= cutoff for a, b in zip(path, path[1:])
                    ),
                    annotated_route_max_gap_A=max(
                        dd[a, b] for a, b in zip(path, path[1:])
                    ),
                )
            )
        print("Measured", pdb, flush=True)
    alignment_rows = []
    fit_rows = []
    mapping_rows = []
    transforms = {}
    loo_rows = []
    fad_loo_rows = []
    for mob, ref in PAIRS:
        ar, af, an = cache[mob]
        br, bf, bn = cache[ref]
        if mob == "6PTZ":
            seq = lambda pdb: [
                aa
                for l in sourcefile(src, pdb).read_text().splitlines()
                if l.startswith("SEQRES") and l[11] == "A"
                for aa in l[19:70].split()
            ]
            sm, sr = seq(mob), seq(ref)
            assert len(sm) == len(sr) == 502
            assert [(i, a, b) for i, (a, b) in enumerate(zip(sm, sr)) if a != b] == [
                (323, "ASP", "TYR")
            ]
            am = {
                (v["CA"]["num"], v["CA"]["icode"]): k
                for k, v in ar.items()
                if "CA" in v
            }
            bm = {
                (v["CA"]["num"], v["CA"]["icode"]): k
                for k, v in br.items()
                if "CA" in v
            }
            pairs = pd.DataFrame(
                [
                    dict(
                        mobile=mob,
                        reference=ref,
                        mobile_residue=am[k],
                        reference_residue=bm[k],
                    )
                    for k in sorted(am.keys() & bm.keys())
                ]
            )
            assert [
                (a, b)
                for a, b in zip(pairs.mobile_residue, pairs.reference_residue)
                if a != b
            ] == [("D319", "Y319")]
        else:
            pairs = audit[(audit.mobile == mob) & (audit.reference == ref)].copy()
        # Exclude each nominated chain residue and +/-2 author positions from every backbone fit.
        keep = lambda key, pdb: all(
            abs(int(re.search(r"-?\d+", key).group()) - n) > 2 for n in PATHS[pdb]
        )
        pairs["eligible"] = pairs.mobile_residue.map(
            lambda k: keep(k, mob)
        ) & pairs.reference_residue.map(lambda k: keep(k, ref))
        eligible = pairs[pairs.eligible]
        x = np.array([ar[k]["CA"]["xyz"] for k in eligible.mobile_residue])
        y = np.array([br[k]["CA"]["xyz"] for k in eligible.reference_residue])
        transforms_pair = {
            "FAD14": (*fit(af, bf), None),
            "backbone_all": (*fit(x, y), np.ones(len(x), bool)),
        }
        for c in [2.0, 3.0, 4.0]:
            transforms_pair["core_" + str(int(c)) + "A"] = trimfit(x, y, c)
        allx = np.array([ar[k]["CA"]["xyz"] for k in pairs.mobile_residue])
        ally = np.array([br[k]["CA"]["xyz"] for k in pairs.reference_residue])
        for mode, (r, t, mask) in transforms_pair.items():
            transforms[f"{mob}_to_{ref}_{mode}"] = {
                "rotation_row_vectors": r.tolist(),
                "translation": t.tolist(),
            }
            fit_rows.append(
                dict(
                    mobile=mob,
                    reference=ref,
                    fit=mode,
                    n_original_CA_pairs=len(pairs),
                    n_eligible_CA_pairs=len(eligible),
                    n_fit_atoms=14 if mask is None else int(mask.sum()),
                    fit_RMSD_A=rmsd(af @ r + t, bf)
                    if mask is None
                    else rmsd(x[mask] @ r + t, y[mask]),
                    full_mapped_CA_RMSD_A=rmsd(allx @ r + t, ally),
                    FAD_RMSD_A=rmsd(af @ r + t, bf),
                )
            )
            for j, (ma, rb) in enumerate(zip(PATHS[mob], PATHS[ref])):
                mk = "W" + str(ma)
                rk = "W" + str(rb)
                ax = an[mk]
                bx = bn[rk]
                alignment_rows.append(
                    dict(
                        mobile=mob,
                        reference=ref,
                        fit=mode,
                        site="ABCD"[j],
                        mobile_residue=mk,
                        reference_residue=rk,
                        ring_RMSD_A=rmsd(ax @ r + t, bx),
                        ring_centroid_shift_A=float(
                            np.linalg.norm(ax.mean(0) @ r + t - bx.mean(0))
                        ),
                        ring_plane_angle_deg=angle(ax @ r + t, bx),
                        CA_shift_A=float(
                            np.linalg.norm(
                                ar[mk]["CA"]["xyz"] @ r + t - br[rk]["CA"]["xyz"]
                            )
                        ),
                    )
                )
        # Residue-local backbone fit asks about side-chain pose, not global position.
        for j, (ma, rb) in enumerate(zip(PATHS[mob], PATHS[ref])):
            mk = "W" + str(ma)
            rk = "W" + str(rb)
            xx = coords(ar[mk], ["N", "CA", "C"])
            yy = coords(br[rk], ["N", "CA", "C"])
            r, t = fit(xx, yy)
            alignment_rows.append(
                dict(
                    mobile=mob,
                    reference=ref,
                    fit="local_N_CA_C",
                    site="ABCD"[j],
                    mobile_residue=mk,
                    reference_residue=rk,
                    ring_RMSD_A=rmsd(an[mk] @ r + t, bn[rk]),
                    ring_centroid_shift_A=float(
                        np.linalg.norm(an[mk].mean(0) @ r + t - bn[rk].mean(0))
                    ),
                    ring_plane_angle_deg=angle(an[mk] @ r + t, bn[rk]),
                    CA_shift_A=float(
                        np.linalg.norm(
                            ar[mk]["CA"]["xyz"] @ r + t - br[rk]["CA"]["xyz"]
                        )
                    ),
                )
            )
        r, t, mask = transforms_pair["core_3A"]
        corekeys = set(eligible.index[mask])
        for idx, row in pairs.iterrows():
            mapping_rows.append(
                dict(
                    mobile=mob,
                    reference=ref,
                    mobile_residue=row.mobile_residue,
                    reference_residue=row.reference_residue,
                    eligible_for_fit=bool(row.eligible),
                    retained_core_3A=idx in corekeys,
                    after_core_distance_A=float(
                        np.linalg.norm(
                            ar[row.mobile_residue]["CA"]["xyz"] @ r
                            + t
                            - br[row.reference_residue]["CA"]["xyz"]
                        )
                    ),
                )
            )
        # Systematic 10-fold deletion of established core anchors; diagnostic spread, not CI.
        cx = x[mask]
        cy = y[mask]
        terminal_j = min(len(PATHS[mob]), len(PATHS[ref])) - 1
        mk = "W" + str(PATHS[mob][terminal_j])
        rk = "W" + str(PATHS[ref][terminal_j])
        for atom_i, atom_name in enumerate(RINGS["FAD"]):
            take = np.arange(14) != atom_i
            rr, tt = fit(af[take], bf[take])
            fad_loo_rows.append(
                dict(
                    mobile=mob,
                    reference=ref,
                    site="ABCD"[terminal_j],
                    omitted_FAD_atom=atom_name,
                    n_fit_atoms=13,
                    ring_RMSD_A=rmsd(an[mk] @ rr + tt, bn[rk]),
                )
            )
        for fold in range(10):
            take = np.arange(len(cx)) % 10 != fold
            rr, tt = fit(cx[take], cy[take])
            loo_rows.append(
                dict(
                    mobile=mob,
                    reference=ref,
                    site="ABCD"[terminal_j],
                    fold_left_out=fold,
                    n_fit_atoms=int(take.sum()),
                    ring_RMSD_A=rmsd(an[mk] @ rr + tt, bn[rk]),
                )
            )
        # Explicitly audit correspondence of nominated sites to original sequence mapping.
        for ma, rb in zip(PATHS[mob], PATHS[ref]):
            assert (
                (pairs.mobile_residue == "W" + str(ma))
                & (pairs.reference_residue == "W" + str(rb))
            ).any(), (mob, ref, ma, rb)
        print("Aligned", mob, ref, flush=True)
    # Independent implementation checks and baseline reproduction.
    rng = np.random.default_rng(42)
    xx = rng.normal(size=(30, 3))
    rr = Rotation.from_euler("xyz", [20, 30, 40], degrees=True).as_matrix()
    yy = xx @ rr + [5, 7, 9]
    r, t = fit(xx, yy)
    test_err = rmsd(xx @ r + t, yy)
    rot_sci, _ = Rotation.align_vectors(yy - yy.mean(0), xx - xx.mean(0))
    scipy_err = np.max(abs(r - rot_sci.as_matrix().T))
    sphere = dict(xyz=np.zeros(3), element="C", name="C")
    area = sasa([sphere], [sphere])["C"]
    expected = 4 * np.pi * 3.1**2
    other = dict(xyz=np.array([3.1, 0, 0]), element="C", name="C2")
    overlap = sasa([sphere, other], [sphere])["C"]
    expected_overlap = 3 * np.pi * 3.1**2
    align = pd.DataFrame(alignment_rows)
    sites = pd.DataFrame(site_rows)
    chk = align.query(
        "mobile=='4GU5' and reference=='6PU0' and fit=='FAD14'"
    ).ring_RMSD_A.to_numpy()
    prev = np.array([0.840, 0.600, 1.928, 2.156])
    delta = float(np.max(abs(chk - prev)))
    # Coordinate invariance and ring-distance invariance check on actual data.
    r, t = fit(cache["4GU5"][1], cache["6PU0"][1])
    a = cache["4GU5"][2]["W342"]
    b = cache["4GU5"][2]["W394"]
    invariant = abs(cdist(a, b).min() - cdist(a @ r + t, b @ r + t).min())
    checks = dict(
        rigid_transform_RMSD_A=test_err,
        kabsch_vs_scipy_rotation_max_error=float(scipy_err),
        isolated_atom_SASA_error_A2=abs(area - expected),
        two_equal_spheres_SASA_error_A2=abs(overlap - expected_overlap),
        prior_FAD_ring_RMSD_max_difference_A=delta,
        internal_distance_invariance_error_A=float(invariant),
        max_ring_SASA_960_vs_3840_A2=float(
            abs(sites.ring_SASA_A2 - sites.ring_SASA_960_A2).max()
        ),
        max_ring_SASA_mesh_rotation_difference_A2=float(
            abs(sites.ring_SASA_A2 - sites.ring_SASA_rotatedmesh_A2).max()
        ),
        note="Numerical checks; neither crystal-coordinate uncertainty nor biological replication.",
    )
    assert (
        test_err < 1e-10 and scipy_err < 1e-10 and delta < 0.002 and invariant < 1e-10
    )
    assert abs(area - expected) < 1e-10 and abs(overlap - expected_overlap) < 0.25
    frames = {
        "structures": manifests,
        "site_measurements": site_rows,
        "alignments": alignment_rows,
        "fits": fit_rows,
        "mapping_audit": mapping_rows,
        "contacts": contact_rows,
        "connectivity": graph_rows,
        "core_anchor_deletion": loo_rows,
        "FAD_anchor_deletion": fad_loo_rows,
        "alternate_conformers": alt_rows,
    }
    for name, rows in frames.items():
        pd.DataFrame(rows).to_csv(out / (name + ".csv"), index=False)
    # Author-number mapping for the matched mutant is verified above, independent of cross-family alignment.
    ct = pd.DataFrame(contact_rows)
    maps = pd.DataFrame(mapping_rows)
    matched = []
    for mob in ["4GU5", "3CVV", "6PTZ"]:
        mm = maps[(maps.mobile == mob) & (maps.reference == "6PU0")]
        xct = ct[(ct.pdb == mob) & (ct.site == "D")].set_index("neighbor")
        yct = ct[(ct.pdb == "6PU0") & (ct.site == "D")].set_index("neighbor")
        for z in mm.itertuples():
            if z.mobile_residue in xct.index or z.reference_residue in yct.index:
                matched.append(
                    dict(
                        mobile=mob,
                        reference="6PU0",
                        mobile_neighbor=z.mobile_residue,
                        reference_neighbor=z.reference_residue,
                        mobile_within_4A=z.mobile_residue in xct.index,
                        reference_within_4A=z.reference_residue in yct.index,
                        mobile_contact_A=xct.loc[
                            z.mobile_residue, "min_ring_to_heavy_A"
                        ]
                        if z.mobile_residue in xct.index
                        else None,
                        reference_contact_A=yct.loc[
                            z.reference_residue, "min_ring_to_heavy_A"
                        ]
                        if z.reference_residue in yct.index
                        else None,
                    )
                )
    pd.DataFrame(matched).to_csv(out / "mapped_terminal_contacts.csv", index=False)
    aligned_dir = out / "aligned_coordinates"
    aligned_dir.mkdir(exist_ok=True)
    for mob, ref in PAIRS:
        for mode in ["FAD14", "core_3A"]:
            tr = transforms[f"{mob}_to_{ref}_{mode}"]
            r = np.array(tr["rotation_row_vectors"])
            t = np.array(tr["translation"])
            lines = []
            for line in sourcefile(src, mob).read_text().splitlines():
                if line[:6] in ("ATOM  ", "HETATM"):
                    xyz = (
                        np.array(
                            [float(line[30:38]), float(line[38:46]), float(line[46:54])]
                        )
                        @ r
                        + t
                    )
                    line = line[:30] + "".join(f"{v:8.3f}" for v in xyz) + line[54:]
                # Rotated coordinates are for viewing; omit untransformed crystallographic tensors.
                if not line.startswith(
                    (
                        "ANISOU",
                        "SIGUIJ",
                        "SCALE",
                        "ORIGX",
                        "MTRIX",
                        "CRYST1",
                        "REMARK 290",
                        "REMARK 350",
                    )
                ):
                    lines.append(line)
            (aligned_dir / f"{mob}_to_{ref}_{mode}.pdb").write_text(
                "REMARK 999 DERIVED RIGID SUPERPOSITION; NOT A NEW EXPERIMENTAL STRUCTURE\n"
                + "\n".join(lines)
                + "\n"
            )
    (out / "rigid_transforms.json").write_text(json.dumps(transforms, indent=2))
    (out / "validation.json").write_text(json.dumps(checks, indent=2))
    (out / "run_metadata.json").write_text(
        json.dumps(
            dict(
                python=platform.python_version(),
                numpy=np.__version__,
                input_mapping_sha256=hashlib.sha256(
                    (src / "results/alignment_residue_audit.csv").read_bytes()
                ).hexdigest(),
                probe_A=1.4,
                radii_A=RADII,
                points_primary=3840,
                points_check=960,
                terminal_sites_excluded_author_neighbors=2,
                model="first deposited coordinate model",
                water="excluded",
                hydrogen="excluded",
                primary_environment="selected protein chain A + selected full FAD",
                secondary_environment="all deposited nonwater atoms; no symmetry expansion",
                analysis_status="descriptive case comparison; no functional prediction",
            ),
            indent=2,
        )
    )
    print(json.dumps(checks, indent=2))
    print(sites.to_string(index=False))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--source", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    main(args.source, args.out)
