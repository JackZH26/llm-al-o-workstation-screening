"""Check the scientific outputs against independent invariants and reported values.

Run after analyze.py, crystals.py and plots.py. Use --manifest for pristine
release files only. Different renderers can produce different binary PDFs.
"""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from ase.io import read

base = Path(__file__).resolve().parents[1]
D = base / "data"
T = base / "tables"


def ok(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def near(a, b, tol=1e-6):
    np.testing.assert_allclose(a, b, rtol=0, atol=tol)


def table(file, d=T):
    return pd.read_csv(d / (file + ".csv"))


def obj(file, d=T):
    return json.loads((d / (file + ".json")).read_text())


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def manifest():
    mf = base / "MANIFEST.sha256"
    names = set()
    for row in mf.read_text().splitlines():
        sha, rel = row.split("  ", 1)
        p = base / rel
        ok(
            not Path(rel).is_absolute() and ".." not in Path(rel).parts and not p.is_symlink(),
            "unsafe path",
        )
        ok(p.is_file() and rel not in names and digest(p) == sha, rel)
        names.add(rel)
    ok(
        {
            "code/analyze.py",
            "data/spectra.npz",
            "figures/families.pdf",
            "tables/census.json",
            "CITATION.cff",
        }
        <= names,
        "manifest coverage",
    )
    print(f"PASS  {len(names)} release files match their SHA-256 digests.")


def census():
    a = table("decisions")
    j = table("attempts", D)
    ok(a.id.tolist() == [f"T{i}" for i in range(655, 724) if i not in (671, 675)], "design IDs")
    ok((a.passed_A >= a.passed_B).all(), "stages")
    near(
        a[
            [
                "passed_A",
                "A_and_residual",
                "passed_B",
                "smeared_F_bulk",
                "A_bulk_residual",
                "bulk_both_end_residual",
            ]
        ].sum(),
        [39, 21, 3, 17, 11, 10],
    )
    ok(a.query("passed_B == 1").id.tolist() == ["T670", "T674", "T723"], "follow-up")
    ok(a[a.run.isna()].id.tolist() == ["T656"], "static matches")
    ok(a[(a.F_meV_atom <= 120) & (a.U_meV_atom > 120)].id.tolist() == ["T685"], "F/U")
    ok(
        a[a.F_change > 0.01].id.tolist() == ["T656", "T657", "T665", "T669", "T676", "T688"],
        "comparison set",
    )
    ok(len(j) == 705 and len(j[j.status == "completed_accepted"]) == 477, "attempt totals")
    ok(set(j.ranks) == {4} and j.job.nunique() == 705, "job keys")
    near(
        [j.wall_s.sum() / 3600, j.groupby("id").wall_s.sum().median() / 60],
        [54.75970731, 30.99544333],
        1e-5,
    )
    check = j.set_index("job")
    static = a.dropna(subset=["run"])
    ok((check.loc[static.run].status == "completed_accepted").all(), "static status")
    near(check.loc[static.run].max_force, static.force, 1e-6)
    near(check.loc[static.run].max_stress, static.stress, 1e-6)
    r = obj("census")
    near(
        [
            r["n_reduced"],
            r["sets"],
            r["appearances"],
            r["ref_count"],
            r["timer_above300"],
            r["timer_B_above900"],
        ],
        [55, 17, 317, 41, 60, 30],
    )
    near(
        table("arm_summary")[["entries", "records", "R", "B"]],
        [[28, 17, 8, 1], [22, 10, 7, 0], [17, 12, 6, 2]],
    )
    near(table("elements").query("k==6").iloc[0], [6, 5005, 2002, 715, 8, 46])
    near(
        [len(obj("reference_pool", D)), len(obj("end_mixtures")), len(table("settings", D))],
        [166, 67, 267],
    )
    z = table("contacts").dropna()
    near(table("contacts").n_Al.sum(), 91)
    ok(table("contacts").seed_furthest_nearest_A.max() < 2.0, "initial coordination")
    near([(z["seed_" + r] != z["static_" + r]).sum() for r in ("2.0", "2.1", "2.2")], [5, 1, 0])
    h = obj("historical_counts")
    near(
        [
            h[k]
            for k in [
                "earlier_n",
                "legacy_count",
                "labels",
                "offsets_over_04",
                "n_plans",
                "launched",
                "late_n",
                "late_fit",
            ]
        ],
        [39, 37, 15, 14, 113, 13, 89, 0],
    )
    near([h["median_gamma"], h["median_one"]], [16.611, 5.052973])
    print(
        "PASS  67 designs, 55 reduced formulas, 705 attempts, 39 A, 21 A with residuals, 3 B."
    )


def controls():
    s = table("control_DOS")
    x = s["delta_0.005"]
    y = s["delta_0.015"]
    near(
        [
            len(s),
            (s.delta_a_pct < 0).sum(),
            s.passes_both.sum(),
            (x > 0).sum(),
            (y > 0).sum(),
            (x * y < 0).sum(),
        ],
        [35, 35, 3, 15, 10, 11],
    )
    near(s.delta_a_pct.median(), -1.310158537)
    r = table("controls")
    ok(r.same_mesh_smear.eq(1).all(), "control settings")
    ok(
        set(r.query("both_within_limits==1").id) == {"T674", "T689", "T696"},
        "control residuals",
    )
    for key, v in obj("earlier_S2", D).items():
        near((v["Al"]["a_A"] / v["Ga"]["a_A"] - 1) * 100, v["relative_a_percent"], 1e-5)
    print("PASS  35 paired cells, 3 with both residual checks, 11 DOS sign changes.")


def bands():
    q = table("responses")
    m = table("support_summary")
    u = table("directions", D)
    ok(len(q) == 190 and len(m) == 27 and len(u) == 95 and u.key.is_unique, "optical counts")
    static = table("screen", D).set_index("id").run
    ok((u.base == u.id.map(static)).all(), "neutral matches")
    ok((m.narrow_key != m.broad_key).sum() == 6, "maximum changed")
    near(
        [m.narrow_max.median(), m.broad_max.median(), m.narrow_max.max(), m.broad_max.max()],
        [4.785, 4.2555, 8.2558, 5.3839],
    )
    near(
        [
            m.narrow_max.corr(m.broad_max, method="spearman"),
            (m.narrow_nonspanning_share > 0.5).sum(),
            (m.broad_nonspanning_share > 0.5).sum(),
        ],
        [0.8144078144, 5, 2],
    )
    ok(q.dN.abs().max() < 5e-6 and q.deta.abs().max() < 0.0015, "rounded identities")
    ok(
        m[["narrow_abs_residual", "broad_abs_residual"]].max().max() < 0.0014,
        "remaining rank weights",
    )
    v = q.query("key=='T723_01' and width_Ry==0.005").iloc[0]
    near([v.tracked, v.eta, v.nonstraddling_eta], [8.2558, 46.647, 46.6301])
    r = obj("doublet")
    near(
        [r["max_neutral_eV"], r["weight_axis"], r["abs_cos_opt"]],
        [-0.09947071214, 1 / 64, 0.99999914966],
    )
    near(table("refilling").D_contribution, [8.2543368, 4.2736813])
    ok(table("step_sizes").maximum.min() > 0.18, "spacings")
    ok((u.pair_s > 300).sum() == 35, "time")
    print(
        "PASS  95 signed directions, 190 weighted records, 27 structures, 1 then 0 maxima at or above 7 eV/angstrom."
    )


def lattice():
    d = obj("mode_checks")
    err = max(r["max_error"] for r in d.values())
    ok(len(d) == 10 and err < 0.00016, "mode accuracy")
    near(
        [d[k]["nu"] for k in ("W_old", "W_alt", "W_M2", "T671_M", "T675_M", "T724_Z")],
        [157.4243, 81.26605, -135.03863, -155.61628, -129.66118, -77.65825],
        0.0001,
    )
    near([d["W_old"]["max_overlap"], d["W_alt"]["max_overlap"]], [0.94289838, 0.98144614])
    near(
        [d["T724_Gamma"]["projected_min"], d["T724_Gamma"]["QE_ASR_min"]],
        [13.733306, 15.004864],
    )
    near(
        sorted(x["energy_meV_24atoms"] for x in obj("Z_projections").values()),
        [7.77042, 48.0262],
        0.0001,
    )
    m = table("harmonic_estimates")
    ok(len(m) == 24, "harmonic estimates")
    near(
        m[m.width_Ry == 0.015].sort_values("system")[["Tc13", "Tc10"]],
        [[39.8563, 47.1281], [25.3877, 32.7397], [34.0334, 42.3051], [30.735, 38.8584]],
        0.0001,
    )
    near(table("basal_spacings").two_theta_1, [5.39686, 10.34920, 9.80843], 0.00001)
    print(f"PASS  10 matrices, largest frequency mismatch {err:.6f} cm^-1, 24 harmonic sums.")


def files():
    for f in D.glob("*.npz"):
        with np.load(f, allow_pickle=False) as arrays:
            for k, x in arrays.items():
                ok(x.dtype.kind in "iufcU", k)
                if x.dtype.kind != "U":
                    ok(np.all(np.isfinite(x)), k)
    expected = {k: v["static"] for k, v in obj("coordinates", D).items() if "static" in v}
    expected.update(obj("example_cells", D))
    ok(
        len(expected) == 69
        and set(p.stem for p in (base / "structures").glob("*.cif")) == set(expected),
        "CIF membership",
    )
    for k, x in expected.items():
        c = read(base / "structures" / (k + ".cif"))
        ok(c.get_chemical_symbols() == x["symbols"], k)
        a = np.array(x["cell"])
        near(c.cell.array @ c.cell.array.T, a @ a.T, 1e-5)
        dx = c.get_scaled_positions() - np.array(x["xyz"]) @ np.linalg.inv(a)
        near(dx, np.round(dx), 1e-6)
    figs = [
        "families",
        "screen",
        "controls",
        "smearing",
        "phonons",
        "benchmarks",
        "temperature",
        "residuals",
    ]
    for name in figs:
        b = (base / "figures" / (name + ".pdf")).read_bytes()
        ok(b.startswith(b"%PDF-") and b"%%EOF" in b[-128:] and len(b) > 12000, name)
    print("PASS  69 CIFs round-trip, 8 figure PDFs, numeric arrays load with pickle disabled.")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--manifest",
        action="store_true",
        help="also verify exact hashes for a pristine release",
    )
    args = p.parse_args()
    if args.manifest:
        manifest()
    census()
    controls()
    bands()
    lattice()
    files()
    print("All scientific checks passed.")
