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
            "tables/post_comparison.csv",
            "tables/rank_bounds.csv",
            "tables/sensitivity_summary.json",
            "data/ga_statics.json",
            "data/optical_sources.csv",
            "tables/paired_refilling.csv",
            "tables/energy_sampling.csv",
            "tables/selection.csv",
            "figures/sampling.pdf",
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


def rank_intervals():
    """Recompute rank bounds directly from neutral spectra and listed band terms."""
    q = table("rank_bounds").set_index(["key", "width_Ry"])
    ok(q.index.is_unique, "unique probe and width")
    b = table("band_weights", D)
    ok(not b.duplicated(["key", "width", "band"]).any(), "duplicate rank label")
    directions = table("directions", D).set_index("key")
    ok(len(q) == 190, "rank intervals")
    eps = 5e-5
    with np.load(D / "spectra.npz", allow_pickle=False) as raw:
        for key, d in directions.iterrows():
            e = raw[key + "_E"][0]
            w = raw[key + "_kw"][:, -1]
            spans = (e.min(0) <= 0) & (e.max(0) >= 0)
            for width in (5, 15):
                r = q.loc[(key, width / 1000)]
                delta = 13.605693122994 * width / 1000
                # Stable for both signs of e, including remote occupied states.
                y = np.exp(-np.abs(e) / delta)
                v = (w[:, None] * y / (delta * (1 + y) ** 2)).sum(axis=0)
                low, high = 0.0, d[f"eta{width:03d}"] + eps
                for row in b[(b.key == key) & (b.width == width)].itertuples():
                    ok(1 <= row.band <= e.shape[1], "rank index")
                    if spans[row.band - 1]:
                        low += max(row.eta - eps, 0)
                    else:
                        high -= max(row.eta - eps, 0)
                ok(0 <= low <= high and r.id == d.id, key)
                near([r.eta, r.tracked], [d[f"eta{width:03d}"], d[f"D{width:03d}"]])
                near([r.N, r.fraction_S], [v.sum(), v[spans].sum() / v.sum()])
                near([r.eta_S_min, r.eta_S_max], [low, high])
                near([r.C_S_min, r.C_S_max], np.sqrt([low, high]) / np.sqrt(v.sum()))
                near([r.D_S_min, r.D_S_max], np.sqrt([low, high]) / np.sqrt(v[spans].sum()))
    for width in (0.005, 0.015):
        subset = q.xs(width, level="width_Ry")
        for col in ("C_S", "D_S"):
            lead = subset.at["T723_02", col + "_min"]
            other = subset.drop("T723_02")[col + "_max"].max()
            ok(lead > other, f"rank ordering at {width}")
        ok(subset.C_S_max.max() < 7, "full denominator")
    print(
        "PASS  190 intervals from raw spectra. T723_02 leads under both normalizations at both widths."
    )


def sensitivity():
    p = table("post_comparison").set_index("id")
    ok(p.index.is_unique, "unique post-comparison design")
    s = table("decisions").query("passed_A == 1").set_index("id")
    ok(len(p) == len(s) == 39 and set(p.index) == set(s.index), "comparison IDs")
    j = table("attempts", D)
    for key, d in s.iterrows():
        r = p.loc[key]
        group = j[j.id == key].sort_values("started_utc").reset_index(drop=True)
        (ix,) = group.index[group.job == d.run]
        later = group.iloc[ix + 1 :]
        ok(r.comparison == d.run and r.residual_ok == d.residual_ok, "static reference")
        for label, part in (
            ("later", later),
            ("static", later.query("calculation=='scf'")),
            ("relaxation", later.query("calculation=='vc-relax'")),
        ):
            near([r[label + "_attempts"], r[label + "_s"]], [len(part), part.wall_s.sum()])
    flagged = p[p.residual_ok == 0]
    a = obj("sensitivity_summary")
    m = a["wall_times"]
    near(
        [
            len(flagged),
            flagged.later_attempts.sum(),
            flagged.static_attempts.sum(),
            flagged.relaxation_attempts.sum(),
            flagged.later_s.sum() / 3600,
        ],
        [18, 206, 181, 25, 14.98788289],
    )
    near(
        [
            m["flagged_designs"],
            m["incomplete_or_failed_attempts"],
            m["incomplete_or_failed_h"],
            m["later_attempts"],
            m["later_h"],
            m["later_percent"],
            m["later_static_h"],
            m["later_relaxation_h"],
        ],
        [18, 228, 30.37282847, 206, 14.98788289, 27.37027575, 11.48760186, 3.50028103],
    )
    c = table("control_DOS").set_index("id")
    x, y = c["delta_0.005"], c["delta_0.015"]
    near(a["median_smaller_magnitude_among_reversals"], 0.01742356482)
    floors = a["control_contrasts"]
    near(
        [[f["min_abs_delta_exclusive"], f["pairs"], f["sign_changes"]] for f in floors],
        [[0, 35, 11], [0.01, 31, 8], [0.05, 14, 3], [0.1, 9, 2]],
    )
    for f in floors:
        use = (x.abs() > f["min_abs_delta_exclusive"]) & (
            y.abs() > f["min_abs_delta_exclusive"]
        )
        ids = c.index[use & ((x > 0) != (y > 0))].tolist()
        ok(
            use.sum() == f["pairs"]
            and ids == f["changed_ids"]
            and len(ids) == f["sign_changes"],
            "DOS changes",
        )
    print(
        "PASS  206 later attempts across 18 flagged designs, 14.99 h. DOS sign changes at four cutoffs."
    )


def sampling_checks():
    summary = table("optical_sources", D).set_index("key")
    probes = table("directions", D).set_index("key")
    denom = table("band_weights", D).groupby(["key", "width"]).size().unstack()
    ok(
        summary.index.is_unique and set(summary.index) == set(probes.index) == set(denom.index),
        "source IDs",
    )
    ok(summary.summary_sha256.str.fullmatch("[0-9a-f]{64}").all(), "receipt format")
    correspond = summary.join(probes[["id"]]).groupby("id").summary_sha256.nunique()
    ok(correspond.eq(1).all() and summary.summary_sha256.nunique() == 27, "summary map")
    near(summary[["n005", "n015"]], denom.loc[summary.index, [5, 15]])
    cases = table("energy_sampling")
    ok(cases.run.is_unique and len(cases) == 33, "sampling count")
    base = cases[cases.series == "screen"].set_index("id")
    ok(len(base) == 27 and set(base.index) == set(probes.id), "neutral spectra")
    near(
        [
            (base.nearest_meV > base.scale_meV).sum(),
            (base.nearest_span_meV > base.scale_meV).sum(),
            (base.nearest_meV > base.half_width_meV).sum(),
        ],
        [6, 7, 0],
    )
    near(
        [
            base.loc["T723", n]
            for n in ("nearest_meV", "nearest_span_meV", "fraction_half_width")
        ],
        [99.470712139, 115.194123798, 0.7334102996],
    )
    with (
        np.load(D / "spectra.npz", allow_pickle=False) as z,
        np.load(D / "followup_spectra.npz", allow_pickle=False) as f,
    ):
        for c in cases.itertuples():
            if c.series == "screen":
                key = probes.index[probes.id == c.id][0]
                ok(c.run == probes.at[key, "base"], c.run)
                e = z[key + "_E"][0]
                kw = z[key + "_kw"][:, 3]
            else:
                e = f[c.run + "_ev"]
                kw = f[c.run + "_kw"][:, 3]
            x = e.min(0) * e.max(0) <= 0
            scale = 13.605693122994 * 0.005
            half = 2 * np.log(1 + np.sqrt(2)) * scale
            near(
                [
                    1000 * abs(e).min(),
                    1000 * abs(e[:, x]).min(),
                    x.sum(),
                    scale * 1000,
                    half * 1000,
                ],
                [c.nearest_meV, c.nearest_span_meV, c.n_span, c.scale_meV, c.half_width_meV],
            )
            u = np.exp(-abs(e) / scale)
            w = kw[:, None] * u / (1 + u) ** 2
            near(
                [w[abs(e) <= v].sum() / w.sum() for v in [scale, half]],
                [c.fraction_scale, c.fraction_half_width],
            )
    rank = table("rank_bounds")
    s = table("screen", D).set_index("id")
    results = table("selection")
    good = set(s.index[(s.force < 0.03) & (s.stress < 0.30)])
    ok(
        len(results) == 16
        and not results.duplicated(["width_Ry", "criterion", "metric"]).any(),
        "ranking conditions",
    )
    for rec in results.itertuples():
        q = rank[rank.width_Ry == rec.width_Ry].copy()
        if rec.criterion == "one_index":
            q = q[q.key.str.endswith("_01")]
        elif rec.criterion in ("R", "R_FD"):
            q = q[q.id.isin(good)]
            if rec.criterion == "R_FD":
                q = q[q.key.isin(probes.index[probes.smear == "fd"])]
        else:
            ok(rec.criterion == "all", "unknown criterion")
        near([len(q), q.id.nunique()], [rec.directions, rec.designs])
        low, hi = rec.metric + "_min", rec.metric + "_max"
        order = q.sort_values(hi, ascending=False)
        ok(
            order.iloc[0].key == rec.key and order.iloc[1].key == rec.competing_key,
            "leader identity",
        )
        near(
            [order.iloc[0][low], order.iloc[0][hi], order.iloc[1][hi]],
            [rec.lower, rec.upper, rec.competing_upper],
        )
        ok(rec.lower > rec.competing_upper, "overlap in comparison")
    winners = results[(results.metric == "C_S") & (results.criterion == "R")].sort_values(
        "width_Ry"
    )
    ok(winners.key.tolist() == ["T685_01", "T713_01"], "eligibility")
    print(
        "PASS  27 screening and 6 refined spectra. 16 eligibility and normalization comparisons."
    )


def fixed_counts():
    control = obj("ga_statics", D)
    pairs = table("Al_Ga", D).set_index("id")
    settings = table("settings", D).query("kind=='control'").set_index("key")
    ok(set(pairs.index) == set(control) == set(settings.index), "Ga controls")
    for k, v in control.items():
        b = np.asarray(v["cell"])[:2]
        area = np.sqrt(np.linalg.det(b @ b.T))
        ok(v["run"] == settings.at[k, "run"], k)
        ok(len(v["xyz"]) == len(v["forces"]) == len(v["symbols"]), k)
        near(
            [area, np.linalg.norm(v["forces"], axis=1).max(), np.linalg.norm(v["stress"], 2)],
            pairs.loc[k, ["Ga_A2", "Ga_force", "Ga_stress"]].to_numpy(float),
        )
    t = table("paired_refilling").set_index("id")
    ok(len(t) == 33 and set(t.index) == set(pairs.index[pairs.Al_smearing == "fd"]), "FD pairs")
    with np.load(D / "paired_spectra.npz", allow_pickle=False) as spectra:
        for k, v in t.iterrows():
            for el in ["Al", "Ga"]:
                energies = spectra[k + "_" + el + "_en"]
                kw = spectra[k + "_" + el + "_kw"][:, 3, None]
                for m, shift in [(5, 0), (15, v[el + "_shift_eV"])]:
                    delta = m * 13.605693122994 / 1000
                    f = 1 / (1 + np.exp(np.clip((energies - shift) / delta, -700, 700)))
                    near((f * kw).sum(), v[el + "_count"])
                    if m == 15:
                        near((kw * f * (1 - f)).sum() / (2 * delta), v[el + "_refilled"])
            near(v.Al_refilled - v.Ga_refilled, v.delta15_refilled)
    old = t.delta5 * t.delta15 < 0
    new = t.delta5 * t.delta15_refilled < 0
    near(t.reversal_fixed, old.astype(int))
    near(t.reversal_refilled, new.astype(int))
    near(
        [old.sum(), new.sum(), old[t.passes_both == 1].sum(), new[t.passes_both == 1].sum()],
        [11, 11, 1, 2],
    )
    ok(t.index[old ^ new].tolist() == ["T689", "T711"], "refilled flips")
    print(
        "PASS  35 Ga lattices and residual tensors. The refilled contrast changes for T689 and T711."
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
        "sampling",
    ]
    for name in figs:
        b = (base / "figures" / (name + ".pdf")).read_bytes()
        ok(b.startswith(b"%PDF-") and b"%%EOF" in b[-128:] and len(b) > 12000, name)
    print("PASS  69 CIFs round-trip, 9 figure PDFs, numeric arrays load with pickle disabled.")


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
    rank_intervals()
    sensitivity()
    sampling_checks()
    fixed_counts()
    lattice()
    files()
    print("All scientific checks passed.")
