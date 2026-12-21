"""Portable computations for the article. No access to the private repository is needed."""

import json
import math
from collections import Counter
from fractions import Fraction
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.constants import atomic_mass, c, electron_volt
from scipy.optimize import linprog
from scipy.special import expit

ROOT = Path(__file__).resolve().parents[1]
D = ROOT / "data"
T = ROOT / "tables"
HA = 27.211386245988


def load(file):
    return json.loads((D / file).read_text())


def csv(name):
    return pd.read_csv(D / (name + ".csv"))


def put(name, rows):
    pd.DataFrame(rows).to_csv(
        T / (name + ".csv"), index=False, float_format="%.10g", lineterminator="\n"
    )


def compact(value):
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, np.generic):
        return value.item()
    raise TypeError(type(value))


def save(name, res):
    (T / (name + ".json")).write_text(
        json.dumps(res, default=compact, indent=2, sort_keys=True, allow_nan=False) + "\n"
    )


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def close(x, y, tol=1e-7):
    np.testing.assert_allclose(x, y, atol=tol, rtol=0)


def frequencies():
    matrices = np.load(D / "force_matrices.npz", allow_pickle=False)
    calc = {}
    modes = []
    actual = {}
    for k in csv("direct_phonons").key:
        mass = matrices[k + "_mass"]
        M = np.sqrt(mass).repeat(3)
        A = matrices[k + "_K"] / np.outer(M, M)
        A = (A + A.T.conj()) / 2
        v, Q = np.linalg.eigh(A)
        wn = np.sign(v) * np.sqrt(abs(v)) * 109737.31568
        close(wn, matrices[k + "_nu"], 0.01)
        symbols = matrices[k + "_symbol"]
        P = abs(Q[:, 0].reshape(-1, 3)) ** 2
        content = {el: float(P[symbols == el].sum()) for el in sorted(set(symbols))}
        calc[k] = dict(
            nu=wn[0],
            nu2=wn[1],
            min_element_fractions=content,
            Bz_mass_fraction=P[symbols == "B", 2].sum(),
            max_error=abs(wn - matrices[k + "_nu"]).max(),
        )
        optical = []
        if k.endswith("Gamma"):
            tr = np.kron(np.sqrt(mass)[:, None], np.eye(3))
            V = np.linalg.qr(tr, mode="complete")[0][:, 3:]
            e = np.linalg.eigvalsh(V.conj().T @ A @ V)
            optical = np.sign(e) * np.sqrt(abs(e)) * 109737.31568
            calc[k]["projected_min"] = min(optical)
            if k == "T724_Gamma":
                # QE crystal ASR projects force constants before mass scaling.
                calc[k]["QE_ASR_min"] = matrices["T724_ASR"][3:].min()
        for i, w in enumerate(wn):
            modes.append(
                dict(
                    job=k,
                    rank=i + 1,
                    raw_cm=w,
                    optical_projection_cm=optical[i - 3] if len(optical) and i > 2 else None,
                )
            )
        actual[k] = (A, Q)
    for key in ["W_old", "W_alt"]:
        q = actual["W_M2"][1][:, 0]
        check(np.array_equal(matrices["W_M2_symbol"], matrices[key + "_symbol"]), key)
        ov = abs(actual[key][1].conj().T @ q) ** 2
        calc[key].update(
            max_overlap=ov.max(),
            nearest_rank=ov.argmax() + 1,
            nearest_wn=matrices[key + "_nu"][ov.argmax()],
            overlap_first=ov[0],
            projected_cm2=(q.conj() @ actual[key][0] @ q).real * 109737.31568**2,
        )
    put("direct_modes", modes)
    save("mode_checks", calc)
    print(
        "Dynamical matrices",
        len(calc),
        "largest frequency residual (cm^-1)",
        max(x["max_error"] for x in calc.values()),
    )
    return calc


def followup():
    extra = load("followup_cells.json")
    mz = np.load(D / "followup_spectra.npz", allow_pickle=False)
    fm = np.load(D / "force_matrices.npz", allow_pickle=False)
    follow = {}
    fields = []
    ref = [z for k, z in extra.items() if "888_tight" in k][0]
    for job, z in extra.items():
        if not job.startswith("t724") or "Zcheck" in job:
            continue
        close(z["cell"], ref["cell"], 1e-6)
        close(z["xyz"], ref["xyz"], 1e-6)
        e = mz[job + "_ev"]
        w = mz[job + "_kw"][:, 3]
        close(w.sum(), 2.0, 1e-7)
        der = kernel(e, 0.005) * w[:, None]
        fields.append(
            dict(
                run=job,
                mesh=z["mesh"],
                max_force=z["force"],
                max_stress=z["stress"],
                deltaF_meV_atom=1000 * HA * (z["F_Ha"] - ref["F_Ha"]) / 12,
                DOS=der.sum(),
                rank21_22_fraction=der[:, 20:22].sum() / der.sum(),
                rank22_max=e[:, 21].max(),
            )
        )
    put("grid_checks", fields)
    base = [z for k, z in extra.items() if "Zcheck_u000" in k][0]
    for job, z in extra.items():
        if "Zcheck" not in job or "u000" in job:
            continue
        du = np.subtract(z["xyz"], base["xyz"])
        close(du[:12], -du[12:], 1e-7)
        mass = np.array([z["masses"][el] for el in z["symbols"]])
        q2 = (mass[:, None] * du**2).sum()
        delta = HA * (z["F_Ha"] - base["F_Ha"])
        u = np.linalg.norm(du, axis=1).max()
        freq = np.sqrt(2 * delta * electron_volt / (q2 * atomic_mass * 1e-20)) / (
            2 * np.pi * c * 100
        )
        # Compare the displacement with the actual lowest Z eigenvector.
        m = np.sqrt(fm["T724_Z_mass"]).repeat(3)
        A = fm["T724_Z_K"] / np.outer(m, m)
        vec = np.linalg.eigh((A + A.T.conj()) / 2)[1][:, 0]
        dq = du[:12].ravel() * m
        proj = abs(vec.conj() @ dq) ** 2 / (dq @ dq)
        follow[job] = dict(
            u_A=u,
            energy_meV_24atoms=delta * 1000,
            energy_over_u2_eV_A2=delta / u**2,
            effective_cm=freq,
            Q2_amu_A2=q2,
            Z_eigenvector_overlap2=proj,
        )
    save("Z_projections", follow)
    return fields, follow


def kernel(ev, width_Ry):
    width = width_Ry * HA / 2
    u = expit(-abs(ev) / width)
    return u * (1 - u) / width


def ad_value(lam, wlog, w2, mu):
    den = lam - mu * (1 + 0.62 * lam)
    if den <= 0:
        return 0.0
    f1 = (1 + (lam / (2.46 * (1 + 3.8 * mu))) ** 1.5) ** (1 / 3)
    r = w2 / wlog
    f2 = 1 + (r - 1) * lam**2 / (lam**2 + (1.82 * (1 + 6.3 * mu) * r) ** 2)
    return f1 * f2 * wlog / 1.2 * np.exp(-1.04 * (1 + lam) / den)


def historical():
    h = csv("historical_modes")
    results = []
    for (system, width), allm in h.groupby(["system", "width_Ry"]):
        m = allm[(allm.iq > 1) | (allm.branch > 3)]
        check(m.freq_cm.min() > 10 and m.lambda_mode.min() >= 0, (system, width))
        count = allm.groupby("iq").star.first().sum()
        check(count == math.prod(map(int, allm.grid.iloc[0].split("x"))), system)
        wt = m.lambda_mode * m.star / count
        lam = wt.sum()
        w = m.freq_cm * 1.438776877
        log = np.exp(np.average(np.log(w), weights=wt))
        rms = np.sqrt(np.average(w * w, weights=wt))
        results.append(
            dict(
                system=system,
                grid=allm.grid.iloc[0],
                width_Ry=width,
                min_sampled_cm=m.freq_cm.min(),
                lam=lam,
                wlog=log,
                w2=rms,
                **{
                    f"Tc{mu}": ad_value(lam, log, rms, mu * 0.01)
                    for mu in (10, 11, 12, 13, 14, 15)
                },
            )
        )
    put("harmonic_estimates", results)
    print("Recomputed", len(results), "historical quadratures at fixed inputs.")
    return pd.DataFrame(results)


def response():
    prob = csv("directions")
    ranks = csv("band_weights")
    data = np.load(D / "spectra.npz", allow_pickle=False)
    checks = []
    band_stats = []
    curves = []
    comparisons = []
    anchor = load("MgB2_anchors.json")
    for key, x in prob.set_index("key").iterrows():
        ref, plus, minus = data[key + "_E"]
        kw = data[key + "_kw"]
        w = kw[:, -1, None]
        close(w.sum(), 2)
        du = data[key + "_disp"]
        heff = np.linalg.norm(du) / np.sqrt(2)
        close(0.01 / heff, x.scale, 1e-7)
        # Energy-rank diagnostics, with no reconstructed wavefunction identities.
        pair = (plus - minus) / (2 * heff)
        square = ((plus - ref) ** 2 + (minus - ref) ** 2) / (2 * heff**2)
        above = ref.min(axis=0) > 0
        below = ref.max(axis=0) < 0
        flags = above | below
        if key == "T723_01":
            # The axial subspace consists of energy ranks 21 and 22 (one-based).
            ax = np.linalg.norm(kw[:, :2] - kw[:, :2].round(), axis=1) < 1e-6
            close(w[ax].sum() / 2, 1 / 64)
            check(np.max(ref[:, 20:22]) < 0, "pair straddles zero")
            gaps = np.stack([en[ax, 21] - en[ax, 20] for en in (ref, plus, minus)])
            # Difference between split rank branches in each sign. No individual assignment.
            split = (gaps[1] + gaps[2]) / (4 * heff)
            check(gaps[0].max() < 1e-4, "nondegenerate pair")
            for width in np.linspace(0.0005, 0.025, 99):
                wf = kernel(ref, width) * w
                band = wf[ax, 20:22].sum(axis=1)
                curves.append(
                    dict(
                        width_Ry=width,
                        N=wf.sum(),
                        ax_rank21_22=band.sum(),
                        weighted_fraction=band.sum() / wf.sum(),
                        D_split=np.sqrt(np.average(split**2, weights=band)),
                        D_contribution=np.sqrt(np.dot(band, split**2) / wf.sum()),
                    )
                )
            save(
                "doublet",
                dict(
                    max_neutral_eV=ref[:, 20:22].max(),
                    min_axial_eV=ref[ax, 20:22].min(),
                    largest_off_axis_eV=ref[~ax, 20:22].max(),
                    min_plus_gap_eV=gaps[1].min(),
                    max_plus_gap_eV=gaps[1].max(),
                    min_minus_gap_eV=gaps[2].min(),
                    max_minus_gap_eV=gaps[2].max(),
                    largest_neutral_splitting_eV=gaps[0].max(),
                    weight_axis=w[ax].sum() / 2,
                    heff_A=heff,
                    abs_cos_opt=abs(np.vdot(du, data["T723_06_disp"]))
                    / (np.linalg.norm(du) * np.linalg.norm(data["T723_06_disp"])),
                ),
            )
        for code in ("005", "015"):
            width = int(code) / 1000
            wf = kernel(ref, width) * w
            dos = wf.sum()
            eta = x["eta" + code]
            d = x["D" + code]
            dt = dos - x["N" + code]
            et = dos * d * d - eta
            check(abs(dt) < 0.00001 and abs(et) < 0.002, (key, width, dt, et))
            rank_eta = np.zeros(ref.shape[1])
            rank_dos = wf.sum(0)
            comp = ranks[(ranks.key == key) & (ranks.width == int(code))]
            for y in comp.itertuples():
                idx = y.band - 1
                close(y.N, rank_dos[idx], 0.000011)
                rank_eta[idx] = y.eta
                band_stats.append(
                    dict(
                        id=x.id,
                        key=key,
                        width_Ry=width,
                        rank=y.band,
                        max_eV=ref[:, idx].max(),
                        min_eV=ref[:, idx].min(),
                        does_not_span_EF=int(flags[idx]),
                        dos=rank_dos[idx],
                        eta_recorded=y.eta,
                    )
                )
            checks.append(
                dict(
                    key=key,
                    id=x.id,
                    width_Ry=width,
                    tracked=d,
                    N=dos,
                    eta=eta,
                    dN=dt,
                    deta=et,
                    sorted_central=np.sqrt(np.sum(wf * pair**2) / dos),
                    sorted_one_sided_pool=np.sqrt(np.sum(wf * square) / dos),
                    nonstraddling_weight=rank_dos[flags].sum() / dos,
                    nonstraddling_eta=rank_eta[flags].sum(),
                    unreported_eta=eta - rank_eta.sum(),
                    nonstraddling_share=rank_eta[flags].sum() / eta if eta > 0.001 else None,
                )
            )
        for grid, z in anchor.items():
            comparisons.append(
                dict(
                    key=key,
                    id=x.id,
                    reference=grid,
                    ratio_D=x.D005 / z["D_eV_A"],
                    ratio_eta=x.eta005 / z["eta_eV_A2"],
                    global_branch=int(
                        x.D005 >= max(7, 1.35 * z["D_eV_A"])
                        and x.eta005 >= 1.5 * z["eta_eV_A2"]
                    ),
                )
            )
    put("responses", checks)
    put("band_support", band_stats)
    put("axial_sweep", curves)
    put("reference_ratios", comparisons)
    # Directions here are intended as repeated probes, not replicates.
    angles = []
    for tag, g in prob.groupby("id"):
        for k1, k2 in combinations(g.key, 2):
            dx, dy = data[k1 + "_disp"], data[k2 + "_disp"]
            angles.append(
                dict(
                    id=tag,
                    left=k1,
                    right=k2,
                    abs_cos=abs(np.vdot(dx, dy)) / (np.linalg.norm(dx) * np.linalg.norm(dy)),
                )
            )
    put("angles", angles)
    pk = []
    for tag, g in prob.groupby("id"):
        a = g.loc[g.D005.idxmax()]
        b = g.loc[g.D015.idxmax()]
        pk.append(
            dict(
                id=tag,
                n=len(g),
                narrow_key=a.key,
                broad_key=b.key,
                narrow_max=a.D005,
                broad_at_narrow=a.D015,
                broad_max=b.D015,
                eta_at_narrow=a.eta005,
                eta_at_broad=b.eta015,
                strictly_above7=int(a.D005 >= 7),
            )
        )
    put("candidate_maxima", pk)
    out = pd.DataFrame(pk)
    print(
        "Spectrum checks",
        len(checks),
        "candidate maxima",
        len(pk),
        "above floor",
        sum(out.narrow_max >= 7),
        sum(out.broad_max >= 7),
    )
    return out


def optmix(comp, pool, which):
    tags = [p for p, k in sorted(pool.items()) if set(k["composition"]) <= set(comp)]
    A = np.array([[pool[tag]["composition"].get(el, 0) for tag in tags] for el in sorted(comp)])
    b = np.array([comp[el] for el in sorted(comp)])
    c = np.array([pool[key][which + "_Ha"] for key in tags])
    sol = linprog(c, A_eq=A, b_eq=b, bounds=(0, None), method="highs")
    check(sol.success, sol.message)
    close(A @ sol.x, b, 1e-7)
    return sol.fun, {
        n: str(Fraction(float(x)).limit_denominator(10000))
        for n, x in zip(tags, sol.x)
        if x > 1e-8
    }


def census():
    s = csv("screen")
    j = csv("attempts")
    settings = csv("settings")
    pool = load("reference_pool.json")
    mix = load("decompositions.json")
    cards = load("design_cards.json")
    cells = load("coordinates.json")
    residuals = load("residuals.json")
    check(s.id.is_unique and j.job.is_unique, "repeated ID")
    check(set(s.id) == set(cards) == set(mix) == set(cells), "membership")
    check((s.lead_s > 0).all() and (j.ranks == 4).all(), "timing")
    check((j.groupby("id").size().values == s.attempts.values).all(), "attempts")
    close(j.groupby("id").wall_s.sum().values, s.attempt_sum_s.values)
    present = set()
    reduced = set()
    member = Counter()
    final = {}
    rows = []
    for row in s.itertuples():
        key = row.id
        r = mix[key]
        count = r["composition"]
        n = sum(count.values())
        coords = cells[key]["seed"]
        check(Counter(coords["symbols"]) == count, key)
        reduced.add(
            tuple((e, x // math.gcd(*count.values())) for e, x in sorted(count.items()))
        )
        present.add(tuple(sorted(count)))
        check([e[0] for e in cards[key]["sites"]] == coords["symbols"], key)
        close([e[1:] for e in cards[key]["sites"]], coords["xyz"], 1e-5)
        check(cards[key]["max_cell_error_A"] < 1e-5, key)
        check(
            (pd.to_datetime(row.first_utc) - pd.to_datetime(row.card_utc)).total_seconds() > 0,
            key,
        )
        if key in residuals:
            v = residuals[key]
            close(np.linalg.norm(v["forces"], axis=1).max(), row.force)
            m = np.array(v["stress"])
            close(abs(np.linalg.eigvalsh(0.5 * (m + m.T))).max(), row.stress)
        else:
            check(key == "T656", key)
        final[key] = {}
        for w, x in r["solutions"].items():
            weights = {k: Fraction(q) for k, q in x["active"].items()}
            cellsum = Counter()
            for k, q in weights.items():
                cellsum.update({el: nat * q for el, nat in pool[k]["composition"].items()})
            check(cellsum == count, key)
            v = sum(pool[k][w + "_Ha"] * float(q) for k, q in weights.items())
            close(v, x["mix_Ha"])
            close(
                (x["candidate_Ha"] - v) * 1000 * HA / n, getattr(row, w + "_meV_atom"), 0.000002
            )
            energy, members = optmix(count, pool, w)
            close(energy, x["end_mix_Ha"])
            close(
                (x["candidate_Ha"] - energy) * HA * 1000 / n,
                getattr(row, w + "_end_pool_meV_atom"),
                0.000002,
            )
            check(energy <= v + 1e-7, key)
            if w == "F":
                member.update(weights.keys())
            final[key][w] = members
    save("end_mixtures", final)
    alga = csv("Al_Ga")
    close(((alga.Al_A2 / alga.Ga_A2) ** 0.5 - 1) * 100, alga.equivalent_length_pct)
    agree = (
        (alga.Al_mesh == alga.Ga_mesh)
        & (alga.Al_smearing == alga.Ga_smearing)
        & (alga.Al_width_Ry == alga.Ga_width_Ry)
    )
    both = (
        (alga.Al_force < 0.03)
        & (alga.Al_stress < 0.30)
        & (alga.Ga_force < 0.03)
        & (alga.Ga_stress < 0.30)
    )
    alga["both_within_limits"] = both.astype(int)
    alga["same_mesh_smear"] = agree.astype(int)
    put("controls", alga)
    s["residual_ok"] = ((s.force < 0.03) & (s.stress < 0.30)).astype(int)
    s["A_and_residual"] = s.passed_A * s.residual_ok
    s["smeared_F_bulk"] = (s.F_meV_atom <= 120).astype(int)
    s["A_bulk_residual"] = s.A_and_residual * s.smeared_F_bulk
    s["bulk_both_end_residual"] = s.A_bulk_residual * (
        (s.F_end_pool_meV_atom <= 120) & (s.U_end_pool_meV_atom <= 120)
    )
    s["fd"] = s.id.isin(settings.query('kind=="candidate" and smearing=="fd"').key)
    s["F_change"] = s.F_end_pool_meV_atom - s.F_meV_atom
    s["group"] = 1 + (s.index // 12)
    put("decisions", s)
    for scheme in ["arm", "group"]:
        summary = (
            s.groupby(scheme)
            .agg(
                entries=("id", "size"),
                records=("passed_A", "sum"),
                R=("A_and_residual", "sum"),
                B=("passed_B", "sum"),
                le120=("smeared_F_bulk", "sum"),
                Rle120=("A_bulk_residual", "sum"),
                robust120=("bulk_both_end_residual", "sum"),
                attempt_seconds=("attempt_sum_s", "sum"),
            )
            .reset_index()
        )
        put(scheme + "_summary", summary)
    # A local sensitivity surface around the original limits. These are conditional
    # counts among observed A advancements. Do not infer outcomes after early stops.
    x = s[s.passed_A == 1]
    for f in [0.01, 0.02, 0.03, 0.04, 0.05, 0.1, 0.15]:
        for u in [0.1, 0.2, 0.3, 0.4, 0.5, 1.0]:
            cond = (x.force < f) & (x.stress < u)
            rows.append(
                dict(
                    force=f,
                    stress=u,
                    number=cond.sum(),
                    advanced_B=x.loc[cond, "passed_B"].sum(),
                )
            )
    put("residual_sensitivity", rows)
    summary = dict(
        count=len(s),
        n_reduced=len(reduced),
        elements=len(set().union(*present)),
        sets=len(present),
        n_exact=Counter(s.nat),
        timed_cards=len(s),
        min_lead_s=s.lead_s.min(),
        max_lead_s=s.lead_s.max(),
        A=s.passed_A.sum(),
        B=s.passed_B.sum(),
        residual_A=x.residual_ok.sum(),
        residual_B=s.query("passed_B==1").residual_ok.sum(),
        attempts=len(j),
        accepted=(j.status == "completed_accepted").sum(),
        hours=j.wall_s.sum() / 3600,
        hours_A_pass=x.attempt_sum_s.sum() / 3600,
        median_min=s.attempt_sum_s.median() / 60,
        initial_above300=(s.seed_attempt_s > 300).sum(),
        timer_above300=(s.elapsed_A_s > 300).sum(),
        timer_B_nonmissing=s.elapsed_B_s.count(),
        timer_B_above900=(s.elapsed_B_s > 900).sum(),
        ref_count=len(member),
        ref_used=member.most_common(5),
        appearances=sum(member.values()),
        changed_F=(s.F_change > 0.01).sum(),
        F120=(s.F_meV_atom <= 120).sum(),
        U120=(s.U_meV_atom <= 120).sum(),
        F120_end=(s.F_end_pool_meV_atom <= 120).sum(),
        U120_end=(s.U_end_pool_meV_atom <= 120).sum(),
        shared_mechanical_F120=x.A_bulk_residual.sum(),
        shared_mechanical_both_end120=x.bulk_both_end_residual.sum(),
        shared_mechanical_FD=(x.fd & (x.residual_ok == 1)).sum(),
        paired=len(alga),
        paired_compliant=both.sum(),
        paired_matching=agree.sum(),
        paired_negative=(alga.equivalent_length_pct < 0).sum(),
        paired_median=alga.equivalent_length_pct.median(),
        paired_range=[alga.equivalent_length_pct.min(), alga.equivalent_length_pct.max()],
        paired_both_median=alga.loc[both, "equivalent_length_pct"].median(),
    )
    save("census", summary)
    print(
        f"Archive check: {len(s)} cards, {len(reduced)} formulas, {len(j)} attempts, {len(s) * 2} balanced LP comparisons."
    )
    return summary


def substitutions():
    specs = np.load(D / "paired_spectra.npz", allow_pickle=False)
    results = []
    for p in pd.read_csv(T / "controls.csv").itertuples():
        r = dict(id=p.id, delta_a_pct=p.equivalent_length_pct, passes_both=p.both_within_limits)
        for w in [0.005, 0.015]:
            for atom in ["Al", "Ga"]:
                name = f"{p.id}_{atom}"
                e = specs[name + "_en"]
                weight = specs[name + "_kw"][:, 3]
                close(weight.sum(), 2)
                r[atom + "_" + str(w)] = (weight @ kernel(e, w).sum(axis=1)) / 2
            r["delta_" + str(w)] = r["Al_" + str(w)] - r["Ga_" + str(w)]
        results.append(r)
    put("control_DOS", results)
    summary = {}
    for group in [results, [r for r in results if r["passes_both"]]]:
        dm = np.array([[r["delta_" + str(w)] for r in group] for w in [0.005, 0.015]])
        summary[str(len(group))] = dict(
            positive=(dm > 0).sum(axis=1),
            negative=(dm < 0).sum(axis=1),
            median=np.median(dm, axis=1),
            sign_switches=(dm.prod(axis=0) < 0).sum(),
            both_up=np.all(dm > 0, axis=0).sum(),
            both_down=np.all(dm < 0, axis=0).sum(),
        )
    save("control_summary", summary)
    print("Paired DOS signs checked at two widths for", len(results), "chemical controls.")


def numerical_support():
    d = csv("directions")
    c = load("coordinates.json")
    spacing = []
    for x in d.itertuples():
        a = np.array(c[x.id]["static"]["cell"])
        b = 2 * np.pi * np.linalg.inv(a).T
        m = np.array(list(map(int, x.mesh.split()[:3])))
        step = np.linalg.norm(b, axis=1) / m
        spacing.append(
            dict(id=x.id, key=x.key, dx=step[0], dy=step[1], dz=step[2], maximum=step.max())
        )
    put("step_sizes", spacing)
    nick = csv("nickelate_examples")
    for p in (2, 4):
        est = 140 * (nick.split_gamma_eV / (2 * 0.635)) ** p
        close(est, nick[f"J{p}_meV"], 0.01)
    hist = csv("historical_modes")
    sensitivity = []
    for (sysid, width), m in hist.groupby(["system", "width_Ry"]):
        n = m.groupby("iq").star.first().sum()
        g = m[(m.iq == 1) & (m.branch > 3)]
        off = m[m.iq != 1]
        frac = (off.lambda_mode * off.star).sum() / n
        part = (g.lambda_mode * g.star).sum() / n
        rw = off.lambda_mode * off.star / n
        w = off.freq_cm * 1.438776877
        lg = np.exp(np.average(np.log(w), weights=rw))
        m2 = np.sqrt(np.average(w * w, weights=rw))
        sensitivity.append(
            dict(
                system=sysid,
                width_Ry=width,
                lambda_Gamma_fraction=part / (frac + part),
                lambda_no_Gamma=frac,
                Tc12_no_Gamma=ad_value(frac, lg, m2, 0.12),
                delta_ASR_optical_max_cm=np.max(abs(g.freq_cm - g.uncorrected_cm)),
            )
        )
    put("gamma_sensitivity", sensitivity)
    print(
        "Reciprocal step range",
        min(q["maximum"] for q in spacing),
        max(q["maximum"] for q in spacing),
    )


def diagnostics():
    # Public validation of chemistry, measurement units and figure-level counts.
    cells = load("coordinates.json")
    local = load("local_contacts.json")
    rows = []
    for q, d in cells.items():
        r = dict(id=q)
        for state, mode in d.items():
            a = np.array(mode["cell"])
            x = np.array(mode["xyz"])
            atoms = np.array(mode["symbols"])
            coords = x @ np.linalg.inv(a)
            # Wrap before building periodic images, accounting for oblique cells.
            coords -= np.floor(coords)
            Al = coords[atoms == "Al"]
            oxygen = coords[atoms == "O"]
            shifts = np.stack(np.meshgrid(*([np.arange(-2, 3)] * 3)), axis=-1).reshape(-1, 3)
            sep = np.linalg.norm(
                (oxygen[None, :, None, :] + shifts[None, None, :, :] - Al[:, None, None, :])
                @ a,
                axis=-1,
            ).reshape(len(Al), -1)
            r["n_Al"] = len(Al)
            r[state + "_furthest_nearest_A"] = sep.min(axis=1).max()
            for rad in (2.0, 2.1, 2.2):
                nn = (sep < rad).sum(axis=1)
                assert np.array_equal(np.sort(nn), np.sort(local[q][state]["counts"][str(rad)]))
                r[state + "_" + str(rad)] = "|".join(map(str, nn))
        rows.append(r)
    put("contacts", rows)
    scatter = []
    for key, d in load("example_cells.json").items():
        h = [1, 1, 1] if key == "NaMg" else [0, 0, 1]
        spacing = 1 / np.linalg.norm(np.linalg.solve(d["cell"], h))
        peaks = np.degrees(2 * np.arcsin(1.5406 * np.arange(1, 4) / (2 * spacing)))
        scatter.append(
            dict(
                cell=key,
                hkl=" ".join(map(str, h)),
                d_A=spacing,
                wavelength_A=1.5406,
                two_theta_1=peaks[0],
                two_theta_2=peaks[1],
                two_theta_3=peaks[2],
            )
        )
    put("basal_spacings", scatter)
    sizes = Counter()
    unique = set()
    for k, v in cells.items():
        el = tuple(sorted(set(v["seed"]["symbols"])))
        sizes[len(el)] += 1
        unique.add(el)
    t = len(set(sum(unique, ())))
    put(
        "elements",
        [
            dict(
                k=n,
                unrestricted=math.comb(t, n),
                O=math.comb(t - 1, n - 1),
                Al_O=math.comb(t - 2, n - 2),
                observed_sets=sum(len(r) == n for r in unique),
                structures=m,
            )
            for n, m in sorted(sizes.items())
        ],
    )
    r = pd.read_csv(T / "responses.csv")
    out = []
    for k, z in pd.read_csv(T / "candidate_maxima.csv").iterrows():
        w = z.to_dict()
        for x, y in [("narrow", 0.005), ("broad", 0.015)]:
            b = r[(r.key == z[x + "_key"]) & (r.width_Ry == y)].iloc[0]
            w[x + "_nonspanning_share"] = b.nonstraddling_share
            w[x + "_abs_residual"] = abs(b.unreported_eta / b.eta)
        out.append(w)
    put("support_summary", out)


def refilling():
    # Shift mu only on the frozen spectrum, as a diagnostic of reweighting.
    from scipy.optimize import brentq

    data = np.load(D / "spectra.npz", allow_pickle=False)
    e = data["T723_01_E"]
    kw = data["T723_01_kw"]
    w = kw[:, 3, None]
    ax = np.linalg.norm(kw[:, :2] - kw[:, :2].round(), axis=1) < 1e-6
    h = np.linalg.norm(data["T723_01_disp"]) / np.sqrt(2)
    v = (e[1:, ax, 21] - e[1:, ax, 20]).sum(0) / (4 * h)
    res = []
    for width in (0.005, 0.015):

        def number(mu):
            return (w * expit((mu - e[0]) / (HA * width / 2))).sum()

        if width == 0.005:
            close(number(0), 51, 1e-6)
        shift = brentq(lambda mu: number(mu) - 51, -2.0, 2.0)
        f = w * kernel(e[0] - shift, width)
        b = f[ax, 20:22].sum(axis=1)
        res.append(
            dict(
                width_Ry=width,
                shift_eV=shift,
                unshifted_electrons=number(0),
                N=f.sum(),
                fraction=b.sum() / f.sum(),
                D_contribution=np.sqrt((b @ v**2) / f.sum()),
                min_separation_eV=min(
                    (e[:, ax, 20] - e[:, ax, 19]).min(), (e[:, ax, 23] - e[:, ax, 21]).min()
                ),
            )
        )
    put("refilling", res)


def audit_history():
    old = csv("legacy")
    earlier = old[old.old_pass]
    plans = csv("preflight")
    late = plans.tail(89)
    early = plans.iloc[:24]
    check((~late.fit.astype(bool)).all() and not late.launched.any(), "final window")
    values = dict(
        earlier_n=len(old),
        legacy_count=int((old.legacy_D >= 13).sum()),
        labels=len(earlier),
        offsets_over_04=(earlier.min_offset_eV > 0.4).sum(),
        median_gamma=earlier.legacy_D.median(),
        median_one=earlier["one_0.20"].median(),
        one_max=earlier.filter(regex="^one_").max().max(),
        n_plans=len(plans),
        launched=plans.launched.sum(),
        earliest_stop=early.query("launched==1").first_stop.value_counts().to_dict(),
        late_first_stops=late.first_stop.value_counts().to_dict(),
        late_n=len(late),
        late_fit=sum(late.fit.astype(bool)),
    )
    save("historical_counts", values)
    return values


def rank_bounds():
    """Bound rank contributions without assuming a value for any unlisted rank."""
    b = pd.read_csv(T / "band_support.csv")
    q = pd.read_csv(T / "responses.csv")
    keys = ["key", "width_Ry"]
    check(not b.duplicated(keys + ["rank"]).any(), "duplicate rank")
    check(not q.duplicated(keys).any(), "duplicate optical record")
    omit = (b.min_eV > 0) | (b.max_eV < 0)
    check(omit.eq(b.does_not_span_EF).all(), "rank classification")
    # The archived numerators, including the total, have four decimal places.
    eps = 5e-5
    b["lower"] = (b.eta_recorded - eps).clip(lower=0)
    subsets = b.groupby(keys + ["does_not_span_EF"]).lower.sum().unstack(fill_value=0)
    fields = ["id", "key", "width_Ry", "tracked", "N", "eta"]
    r = q[fields].copy()
    r["fraction_S"] = 1.0 - q.nonstraddling_weight
    r = r.join(
        subsets.rename(columns={0: "eta_S_min", 1: "outside_min"}), on=keys, validate="1:1"
    )
    r["eta_S_max"] = r.eta + eps - r.pop("outside_min")
    check((r.eta_S_min <= r.eta_S_max).all(), "inconsistent rank contributions")
    check(r.fraction_S.between(0, 1, inclusive="right").all(), "empty denominator")
    for suffix in ("min", "max"):
        # C_S retains the full denominator. D_S changes it to N times fraction_S.
        r["C_S_" + suffix] = np.sqrt(r["eta_S_" + suffix] / r.N)
        r["D_S_" + suffix] = r["C_S_" + suffix] / np.sqrt(r.fraction_S)
    put("rank_bounds", r)
    print(f"Computed intervals for {len(r)} direction and width combinations.")


def sensitivity():
    """Count work after the matched comparison and describe DOS sign sensitivity."""
    jobs = csv("attempts")
    jobs["start"] = pd.to_datetime(jobs.started_utc, utc=True, format="ISO8601")
    decisions = pd.read_csv(T / "decisions.csv")
    cases = decisions[decisions.passed_A == 1]
    totals = []
    for d in cases.itertuples():
        group = jobs[jobs.id == d.id]
        ref = group[group.job == d.run]
        check(len(ref) == 1, d.id)
        later = group[group.start > ref.start.iloc[0]]
        static = later[later.calculation == "scf"]
        relax = later[later.calculation == "vc-relax"]
        check(len(later) == len(static) + len(relax), d.id)
        totals.append(
            dict(
                id=d.id,
                comparison=d.run,
                residual_ok=d.residual_ok,
                later_attempts=len(later),
                later_s=later.wall_s.sum(),
                static_attempts=len(static),
                static_s=static.wall_s.sum(),
                relaxation_attempts=len(relax),
                relaxation_s=relax.wall_s.sum(),
            )
        )
    times = pd.DataFrame(totals)
    put("post_comparison", times)
    failed = jobs[jobs.status == "attempt_incomplete_or_failed"]
    flagged = times[times.residual_ok == 0]
    hours = dict(
        incomplete_or_failed_attempts=len(failed),
        incomplete_or_failed_h=failed.wall_s.sum() / 3600,
        flagged_designs=len(flagged),
        later_attempts=flagged.later_attempts.sum(),
        later_h=flagged.later_s.sum() / 3600,
        later_percent=100 * flagged.later_s.sum() / jobs.wall_s.sum(),
        later_static_h=flagged.static_s.sum() / 3600,
        later_relaxation_h=flagged.relaxation_s.sum() / 3600,
    )
    paired = pd.read_csv(T / "control_DOS.csv").set_index("id")
    x, y = paired["delta_0.005"], paired["delta_0.015"]
    flip = x * y < 0
    small = np.minimum(x.abs(), y.abs())
    contrast = []
    for floor in (0, 0.01, 0.05, 0.10):
        use = small > floor
        contrast.append(
            dict(
                min_abs_delta_exclusive=floor,
                pairs=use.sum(),
                sign_changes=(use & flip).sum(),
                changed_ids=paired.index[use & flip].tolist(),
            )
        )
    save(
        "sensitivity_summary",
        dict(
            wall_times=hours,
            median_smaller_magnitude_among_reversals=small[flip].median(),
            control_contrasts=contrast,
        ),
    )
    print(f"Reviewed later attempts for {len(times)} advancements and {len(paired)} DOS pairs.")


def refilled_pair(e, w):
    """Refill a frozen spectrum at 15 mRy after measuring its 5 mRy integer count."""
    from scipy.optimize import brentq

    def number(shift, width):
        return w @ expit((shift - e) / (width * HA / 2)).sum(1)

    initial = number(0, 0.005)
    count = round(initial)
    close(initial, count, 1e-6)
    shift = brentq(lambda mu: number(mu, 0.015) - count, -2, 2, xtol=1e-13)
    close(number(shift, 0.015), count, 1e-8)
    # The whole stored band window remains well above the shifted chemical potential.
    check(e[:, -1].min() - shift > 5, "upper band cutoff")
    return count, shift, w @ kernel(e - shift, 0.015).sum(1) / 2


def matched_controls():
    """Use the lattice vectors and tensor residuals from each separate static output."""
    coords = load("coordinates.json")
    controls = load("ga_statics.json")
    pairs = csv("Al_Ga")
    summary = pd.read_csv(T / "control_DOS.csv").set_index("id")
    results = []
    check(set(controls) == set(pairs.id) == set(summary.index), "paired control IDs")
    with np.load(D / "paired_spectra.npz", allow_pickle=False) as spec:
        for pair in pairs.itertuples():
            a, g = coords[pair.id]["static"], controls[pair.id]
            check(["Ga" if s == "Al" else s for s in a["symbols"]] == g["symbols"], pair.id)
            for obj, area in [(a, pair.Al_A2), (g, pair.Ga_A2)]:
                close(np.linalg.norm(np.cross(*obj["cell"][:2])), area, 1e-6)
            close(np.linalg.norm(g["forces"], axis=1).max(), pair.Ga_force, 1e-6)
            close(abs(np.linalg.eigvalsh(g["stress"])).max(), pair.Ga_stress, 1e-6)
            if pair.Al_smearing != "fd" or pair.Ga_smearing != "fd":
                continue
            check(pair.Al_width_Ry == pair.Ga_width_Ry == 0.005, pair.id)
            differences = summary.loc[pair.id]
            row = dict(
                id=pair.id,
                passes_both=int(differences.passes_both),
                delta5=differences["delta_0.005"],
                delta15=differences["delta_0.015"],
            )
            for el in ("Al", "Ga"):
                name = pair.id + "_" + el
                n, shift, value = refilled_pair(spec[name + "_en"], spec[name + "_kw"][:, 3])
                row[el + "_count"], row[el + "_shift_eV"], row[el + "_refilled"] = (
                    n,
                    shift,
                    value,
                )
            row["delta15_refilled"] = row["Al_refilled"] - row["Ga_refilled"]
            row["reversal_fixed"] = int(row["delta5"] * row["delta15"] < 0)
            row["reversal_refilled"] = int(row["delta5"] * row["delta15_refilled"] < 0)
            results.append(row)
    put("paired_refilling", results)
    print(f"Recomputed {len(pairs)} paired geometries. Refilled {len(results)} FD pairs.")


def sampling_values(e, w):
    """Measure the proximity of eigenvalues to zero without estimating an unsampled crossing."""
    scale = HA * 0.005 / 2
    half_width = 2 * np.arccosh(np.sqrt(2)) * scale
    span = (e.min(0) <= 0) & (e.max(0) >= 0)
    weight = kernel(e, 0.005) * w[:, None]
    distance = np.abs(e)
    check(span.any() and weight.sum() > 0, "sampling support")
    return dict(
        n_span=int(span.sum()),
        nearest_meV=1000 * distance.min(),
        nearest_span_meV=1000 * distance[:, span].min(),
        scale_meV=1000 * scale,
        half_width_meV=1000 * half_width,
        fraction_scale=weight[distance <= scale].sum() / weight.sum(),
        fraction_half_width=weight[distance <= half_width].sum() / weight.sum(),
    )


def optical_selection():
    """Compare recorded probes with subsets using the static that generated each spectrum."""
    probes = csv("directions").set_index("key")
    screen = pd.read_csv(T / "decisions.csv").set_index("id")
    summaries = {}
    with np.load(D / "spectra.npz", allow_pickle=False) as spec:
        for key, d in probes.iterrows():
            check(d.base == screen.at[d.id, "run"], "different neutral job")
            row = sampling_values(spec[key + "_E"][0], spec[key + "_kw"][:, 3])
            reference = summaries.setdefault(d.id, row)
            close(list(row.values()), list(reference.values()), 1e-6)
    rows = [
        dict(id=i, series="screen", run=screen.at[i, "run"], **v) for i, v in summaries.items()
    ]
    with np.load(D / "followup_spectra.npz", allow_pickle=False) as spectra:
        for run in sorted(k[:-3] for k in spectra.files if k.endswith("_ev")):
            row = sampling_values(spectra[run + "_ev"], spectra[run + "_kw"][:, 3])
            rows.append(dict(id="T724", series="refined", run=run, **row))
    put("energy_sampling", rows)
    scores = pd.read_csv(T / "rank_bounds.csv").join(
        screen[["residual_ok", "fd"]], on="id", validate="m:1"
    )
    results = []
    for width, group in scores.groupby("width_Ry"):
        r = group[group.residual_ok == 1]
        # The index-01 comparison is descriptive. Probe order has no physical calibration.
        sets = {
            "all": group,
            "R": r,
            "R_FD": r[r.fd],
            "one_index": group[group.key.str.endswith("_01")],
        }
        for name, subset in sets.items():
            for metric in ("C_S", "D_S"):
                low, high = metric + "_min", metric + "_max"
                best = subset.loc[subset[low].idxmax()]
                other = subset[subset.key != best.key]
                runner = other.loc[other[high].idxmax()]
                check(best[low] > runner[high], "overlapping rank bounds")
                results.append(
                    dict(
                        width_Ry=width,
                        criterion=name,
                        metric=metric,
                        designs=subset.id.nunique(),
                        directions=len(subset),
                        key=best.key,
                        lower=best[low],
                        upper=best[high],
                        competing_key=runner.key,
                        competing_upper=runner[high],
                    )
                )
    put("selection", results)
    print(
        f"Compared sampled energies in {len(rows)} spectra and {len(results)} conditional orderings."
    )


def main():
    T.mkdir(exist_ok=True)
    audit_history()
    census()
    substitutions()
    numerical_support()
    refilling()
    historical()
    response()
    rank_bounds()
    sensitivity()
    matched_controls()
    optical_selection()
    diagnostics()
    frequencies()
    followup()
    print("Analysis complete.")


if __name__ == "__main__":
    main()
