"""Reproduce the manuscript tables from the RafaMori archive (no new SCF runs).

From the repository root run .venv/bin/python research/20261218_manuscript/analyze.py
and then .venv/bin/python research/20261218_manuscript/figures.py.
"""
from pathlib import Path
import json

import numpy as np
import pandas as pd
from scipy.linalg import null_space

HERE = Path(__file__).resolve().parent
SRC, OUT = HERE.parent, HERE / "data"
OLD = SRC.parent / "analysis4_force/research"
SYS = ["MoriPF", "RAFA16", "RAFA14", "RAFA15"]
NUM = ["k_ester", "k_23-22-20-45", "k_13-20-22-23"]
GEOM = "a13_20_22 ester N_tors edge13_45 d21_45 d23_45".split()
END = "gap Δtau4 Δtau4p W_CN_atomic G".split()
HARTREE = 627.509474


def save(df, name):
    df.to_csv(OUT / name, float_format="%.13g")


def shape(x):
    v = x[[12, 20, 21, 44]] - x[19]
    v /= np.linalg.norm(v, axis=1)[:, None]
    cs = (v @ v.T)[np.triu_indices(4, 1)]
    a = np.sort(np.rad2deg(np.arccos(cs)))
    assert a[-2] - a[-3] > 1e-3
    return np.array([1 - 3/8 * ((cs + 1/3)**2).sum(), (360 - a[-2:].sum()) / 141])


def gradients(x, h):
    b = np.zeros((2, x.size))
    for i in [12, 19, 20, 21, 44]:
        for j in range(3):
            d = np.zeros_like(x)
            d[i, j] = h
            b[:, 3*i+j] = (shape(x+d) - shape(x-d)) / (2*h)
    return b


def shape_curvatures(system):
    """TS Hessian in canonical atom order. Both shape coordinates are dimensionless."""
    maps = json.loads((OLD / "20261027_structure_pseudorings/atom_mapping.json").read_text())
    mp = next(m["canonical_MoriPF_to_state_1based"] for m in maps
              if m["system"] == system and m["role"] == "ts")
    ix = np.array([mp[str(i)]-1 for i in range(1, 58)])
    cart = (3*ix[:, None] + np.arange(3)).ravel()
    with np.load(OLD / f"20261025_full_descriptor_analysis/normal_modes/{system}_ts.npz") as src:
        x = src["coordinates_A"][ix]
        H = src["cartesian_hessian_Eh_bohr2"][np.ix_(cart, cart)] / 0.529177210903**2
        modes = src["cartesian_modes_mass_normalized"][cart]
    cn = np.zeros_like(x)
    cn[44] = (x[44]-x[19]) / np.linalg.norm(x[44]-x[19])
    cn[19] = -cn[44]
    constraints = np.vstack([np.tile(np.eye(3), 57),
                             [np.cross(x-x.mean(0), e).ravel() for e in np.eye(3)],
                             cn.ravel()])
    T = null_space(constraints)
    M = T.T @ H @ T
    mineig = np.linalg.eigvalsh(M)[0]
    assert mineig > 0 and T.shape == (171, 164)
    def k(b):
        w = b @ T
        return HARTREE / np.diag(w @ np.linalg.solve(M, w.T))
    b = gradients(x, 1e-5)
    vals = k(b)
    rel = abs(k(gradients(x, 5e-6))/vals-1).max()
    assert rel < 1e-7
    # A second implementation with Lagrange multipliers tests the projection.
    aug = np.block([[H, constraints.T], [constraints, np.zeros((7, 7))]])
    rhs = np.pad(b, ((0, 0), (0, 7)))
    np.testing.assert_allclose(HARTREE/np.diag(rhs @ np.linalg.solve(aug, rhs.T)), vals, rtol=1e-9)
    eig = np.diag(modes.T @ H @ modes)
    assert (eig < 0).sum() == 1
    v = b @ modes[:, eig > 0]
    alt = HARTREE / np.diag((v / eig[eig > 0]) @ v.T)
    q, tau = shape(x)
    return dict(system=system, q_TS=q, tau4_TS=tau, kq=vals[0], ktau4=vals[1],
                kq_stable=alt[0], ktau4_stable=alt[1], min_eig_Eh_A2=mineig, step_relative_error=rel)


def read(name):
    return pd.read_csv(SRC / name, index_col=0, float_precision="round_trip")


def components(system, state):
    """C20 sigma and O22 transverse subspaces in the local O21-C20-O22 frame."""
    with np.load(SRC / "20261215_J_balance/matrix" / f"{system}_{state}.npz") as src:
        x, ids = src["xyz"], src["ids"]
        block = src["d"][np.ix_(ids == 20, ids == 22)]
        assert block.shape == (5, 5)
        J = src["J"]
        np.testing.assert_allclose((block**2).sum(), J[19, 21], atol=1e-11)
    def unit(a):
        return a / np.linalg.norm(a)
    axis = unit(x[21] - x[19])
    n = unit(np.cross(x[20] - x[19], axis))
    t = np.cross(n, axis)
    z = unit(np.cross(x[20]-x[12], x[21]-x[12]))
    height = abs((x[19]-x[12]) @ z)
    sigma = np.eye(5)
    sigma[2:, 2:] = np.outer(axis, axis)
    transverse = sigma @ block[:, 2:]
    jn, jt = [np.sum((transverse @ a)**2) for a in [n, t]]
    np.testing.assert_allclose(jn+jt, np.sum((transverse @ (np.eye(3)-np.outer(axis,axis)))**2))
    return dict(system=system, state=state, h_C20_A=height, J20_22=J[19,21],
                J22_23=J[21,22], J_sigma_n=jn, J_sigma_t=jt, J_sigma_pi=jn+jt)


def electronic(v):
    states = ["reactant", "ts", "product"]
    o = pd.DataFrame([components(n,s) for n in SYS for s in states]).set_index(["system","state"])
    ref = read("20261217_J_orbitals/sp_states.csv").set_index("state", append=True)
    np.testing.assert_allclose(o.loc[ref.index,"J_sigma_pi"], ref.sigma_pi, atol=1e-12)
    np.testing.assert_allclose(o.xs("ts",level=1).J_sigma_pi, v.J_sigma_pi)
    save(o, "orbitals.csv")
    for c in ["J_sigma_n", "J_sigma_t"]:
        v[c] = o.xs("ts",level=1)[c]
    assert (o.xs("ts",level=1).J_sigma_n > o.xs("reactant",level=1).J_sigma_n).all()
    assert (o.xs("ts",level=1).J_sigma_t < o.xs("reactant",level=1).J_sigma_t).all()
    contrasts = []
    for s,prefix in zip(states, ["R","TS"]):
        a = o.xs(s, level=1)[["J20_22","J22_23"]]
        np.testing.assert_allclose(a, v[[prefix+"_J20_22",prefix+"_J22_23"]])
        b = (a.loc["MoriPF"] - a).drop("MoriPF")
        b["offset_pct"] = (100*b.abs().min(axis=1)/b.abs().max(axis=1)).where(b.prod(axis=1)<0)
        b["state"] = s
        contrasts.append(b)
    save(pd.concat(contrasts).set_index("state", append=True), "optimized_5F_minus_3F.csv")
    candidates = read("20261217_J_orbitals/rank.csv").set_index(["pair","term"])
    assert len(candidates)==78
    r = candidates[SYS].apply(lambda row: v[NUM+["kq"]].corrwith(row), axis=1)
    r["min_r2_phi"] = r[NUM].pow(2).min(axis=1)
    r["rank_phi"] = r.min_r2_phi.rank(ascending=False, method="min")
    r["rank_q"] = r.kq.abs().rank(ascending=False, method="min")
    np.testing.assert_allclose(r.min_r2_phi, candidates.k)
    save(r.sort_values("rank_phi"), "orbitals78.csv")


def symmetry_and_work(profiles, v):
    """Compare the same approach interval on all four paths and check F populations."""
    out = pd.DataFrame(index=v.index)
    for system in SYS:
        p = profiles.loc[(profiles.system == system) & (profiles.s <= 0)].sort_values("s")
        cn = p.CN_A.to_numpy()
        assert (np.diff(cn) < 0).all() and cn[0] >= 2.55 and cn[-1] <= 2.05
        angle_deficit = 360 - p.theta_13_20_21 - p.theta_13_20_22 - p.theta_21_20_22
        for x in [2.55, 2.05]:
            out.loc[system, f"pyramidalization_deg_at_{x}"] = np.interp(
                x, cn[::-1], angle_deficit.to_numpy()[::-1])
    out["W_CN_2.55_to_2.05"] = v.W_common
    out["W_CN_over_Eirc_pct"] = 100*v.W_CN_atomic/v.Eirc
    out["W_CN_minus_MoriPF"] = v.W_CN_atomic-v.W_CN_atomic.loc["MoriPF"]
    out["Eirc_minus_MoriPF"] = v.Eirc-v.Eirc.loc["MoriPF"]
    out["diff_pct"] = 100*out.W_CN_minus_MoriPF/out.Eirc_minus_MoriPF.replace(0,np.nan)
    save(out, "symmetry_work.csv")

    src = pd.read_csv(OLD / "20261112_fluoroorganic_mechanisms/IAO_F_sites.csv")
    f = src.loc[src.role.isin(["reactant","ts"])].copy()
    assert len(f)==28 and f.groupby("role").size().eq(14).all()
    for (system,state), group in f.groupby(["system","role"]):
        with np.load(SRC / "20261215_J_balance/matrix" / f"{system}_{state}.npz") as m:
            xyz, z, ids, dm = m["xyz"], m["Z"], m["ids"], m["d"]
        ring = xyz[22:28]
        n = np.linalg.svd(ring-ring.mean(axis=0), full_matrices=False)[2][-1]
        assert set(group.canonical_F)==set(np.flatnonzero(z==9)+1)
        for row in group.itertuples():
            atom = ids==row.canonical_F
            p = dm[np.ix_(atom,atom)][2:,2:]
            np.testing.assert_allclose(n @ p @ n, row.normal_p_e, rtol=0, atol=1e-6)
    fields = ["normal_p_e","CF_sigma_F_pct","F_normal_LP_F_pct","F_normal_LP_aryl_C_pct"]
    save(f.set_index(["system","role","canonical_F"])[fields], "fluorine.csv")


def main():
    OUT.mkdir(exist_ok=True)
    v = read("20261217_J_orbitals/targets.csv").loc[SYS]
    k = pd.DataFrame([shape_curvatures(n) for n in SYS]).set_index("system")
    save(k, "curvature.csv")
    w = read("20261216_F_to_barrier/data.csv").loc[SYS]
    for col in v.columns.intersection(w.columns):
        np.testing.assert_allclose(v[col], w[col], atol=1e-8)
    v = v.join(w["Fpos R_J20_22 R_J22_23 TS_J20_22 TS_J22_23 TS_q tau4 P_q P_tau TS_CN CNstart W_all W_CN_radial Eirc fraction dE".split()])
    v = v.join(k[["kq", "ktau4"]]).join(read("20261217_J_torsion/values.csv")[["J_sigma_pi"]])
    v = v.join(read("20261102_ts_position_literature/product_reference_energetics.csv")[["reaction_delta_G_kcal_mol"]])
    np.testing.assert_allclose(v[["TS_q", "tau4"]], k[["q_TS", "tau4_TS"]], atol=1e-8)
    np.testing.assert_allclose(v.gap, v.P_q - v.TS_q, atol=1e-9)
    np.testing.assert_allclose(v["Δtau4"], v.P_tau - v.tau4, atol=1e-9)
    np.testing.assert_allclose(v.fraction, 100 * v.W_CN_atomic / v.W_all)
    profiles = pd.read_csv(OLD / "20261027_q_work_lumo/path_profiles.csv")
    for n in SYS:
        pre = profiles[(profiles.system == n) & (profiles.s <= 0)].sort_values("s")
        assert (np.diff(pre.q)>0).all() and pre.s.iloc[-1] == 0
        for word in ["W_all", "W_CN_atomic", "W_CN_radial"]:
            assert abs(np.trapezoid(pre[word], pre.s) - v.loc[n, word]) < 1e-8
        assert abs(pre.E_vs_TS_kcal.iloc[0]+v.loc[n, "Eirc"]) < 1e-9
        v.loc[n, "progress_pct"] = 100*pre.q_progress_from_CN2p55.iloc[-1]
    v["W_other"] = v.W_all - v.W_CN_atomic
    v["work_error"] = v.W_all - v.Eirc
    v["start_minus_separated"] = v.dE - v.Eirc
    v["G_minus_E"] = v.G - v.dE
    v["closure_pct"] = 100*v.W_all/v.Eirc
    v["W_common"] = read("20261215_O22_path/work.csv").query("start==2.55 and end==2.05").W
    assert v.W_common.notna().all()
    symmetry_and_work(profiles, v)
    budget = v[["start_minus_separated","W_CN_atomic","W_other","G_minus_E"]].copy()
    budget.insert(3, "Eirc_minus_W", -v.work_error)
    np.testing.assert_allclose(budget.sum(axis=1), v.G, atol=1e-10)
    budget["G"] = v.G
    save((budget-budget.loc["MoriPF"]).drop("MoriPF"), "barrier_vs_MoriPF.csv")
    electronic(v)
    save(v, "systems.csv")
    save(v.drop(columns="Fpos").corr(), "pearson.csv")

    # H to F is the positive substitution direction throughout this paper.
    fixed = pd.read_csv(SRC / "20261217_F_response/fixed_balance.csv")
    assert len(fixed)==24 and (fixed.dJ20_22 * fixed.dJ22_23 < 0).all()
    f = fixed[fixed.ref == "MoriPF"].copy()
    assert len(f)==12 and (f.dJ20_22 > 0).all()
    f[["dJ20_22","dJ22_23","dN22"]] *= -1
    save(f.rename(columns={"test":"from_pattern"}).set_index(["from_pattern","frame"])[
        ["dJ20_22","dJ22_23","dN22","offset_pct","pair_pct"]], "fixed_R_5F_minus_3F.csv")
    sites = read("20261217_F_response/positions.csv")
    scols = ["R_dJ20_22","R_dJ22_23","TS_dJ20_22","TS_dJ22_23","ddE_kcal_mol"]
    site = -sites[scols]
    site["site"] = sites.site
    site["TS_dJ_sigma_pi"] = -read("20261217_J_orbitals/fixed_TS_J.csv").loc[sites.TS_id, "delta_σπ"].values
    assert (site.ddE_kcal_mol < 0).all()
    save(site, "fixed_sites_5F_minus_4F.csv")

    # Keep the denominator of each historical search, including overlapping variables.
    t = read("20261216_TS_CO/values.csv")
    g = [key for key in t if not key.startswith("Δ") and key not in
         END + "k_22_23 k_20_22 TS_k20 TS_k23 TS_J20_22 P angle_RMS_TS_P".split()]
    xy = t.corr().loc[g, END]
    xy["min_r2"] = xy.pow(2).min(axis=1)
    assert len(g)==54 and set(xy.index[xy.min_r2>=.90])==set(GEOM)
    save(xy.sort_values("min_r2",ascending=False), "geometry54.csv")
    # Compare every geometry with stiffness separately from the five-outcome screen.
    stiff = t[g].apply(lambda x: v[NUM + ["kq"]].corrwith(x)).T
    stiff["min_r2_phi"] = stiff[NUM].pow(2).min(axis=1)
    stiff["rank_phi"] = stiff.min_r2_phi.rank(ascending=False, method="min")
    stiff["min_r2_phi_q"] = stiff[NUM + ["kq"]].pow(2).min(axis=1)
    stiff["in_fig2"] = stiff.index.isin(GEOM)
    assert (stiff.min_r2_phi >= .90).sum() == 14
    assert (stiff.loc[GEOM, "min_r2_phi"] >= .90).all()
    save(stiff.sort_values("rank_phi").rename_axis("descriptor"), "geometry54_stiffness.csv")
    all_k = read("20261218_rigidity/k.csv")
    local = all_k.loc[all_k.center,SYS].drop("20-45").T.join(k[["kq","ktau4"]])
    assert local.shape == (4,16) and (local > 0).all().all()
    scores = local.join(v[GEOM]).corr().loc[local.columns,GEOM]
    scores["min_r2"] = scores.pow(2).min(axis=1)
    scores["rank"] = scores.min_r2.rank(ascending=False,method="min")
    scores["ratio"] = local.max()/local.min()
    scores["r_q"] = local.corr().kq.drop("kq")
    scores["rank_q"] = scores.r_q.abs().rank(ascending=False,method="min")
    save(local.T.join(scores).sort_values("rank").rename_axis("coordinate"), "local16.csv")
    tors = all_k.query("type==4")
    assert len(tors)==145
    ts = tors[SYS].T.join(v[GEOM]).corr().loc[tors.index, GEOM]
    ts["min_r2"] = ts.pow(2).min(axis=1)
    ts["ratio"] = tors.ratio
    ts["ratio_rank"] = tors["rank"]
    ts["correlation_rank"] = ts.min_r2.rank(ascending=False, method="min")
    save(ts.sort_values("min_r2",ascending=False), "torsions145.csv")
    pool = read("20261216_ester_work/network_values.csv")
    assert pool.shape == (4,58)
    rows = []
    for goal in ["G","W_CN_atomic"]:
        r = pool.corr()[goal].drop(goal)
        row = pd.DataFrame({"outcome":goal, "r":r, "rank":r.abs().rank(ascending=False,method="min")})
        for name in SYS:
            row["r_without_"+name] = pool.drop(name).corr()[goal]
        rows.append(row.sort_values("rank"))
    save(pd.concat(rows).rename_axis("descriptor"), "ranks57.csv")
    print(k.round(7).to_string())
    print(v[["progress_pct","W_other","work_error","start_minus_separated","G_minus_E"]].round(6))
    print(ts.iloc[:,:].sort_values("min_r2",ascending=False).head(10).round(4).to_string())
    print(site.round(7).to_string())


if __name__ == "__main__":
    main()
