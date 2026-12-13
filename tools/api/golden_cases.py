"""Case sets of tools/api/golden.py (P8-M4 migration batches, docs/plans/P8_engineering_consolidation.md §4.5).

Each case: id -> CLI arguments. {ex} is the Multiwfn examples directory. Cases include usage errors and run
failures on purpose: their exit code and message are part of the behaviour that must not change silently.
"""
from __future__ import annotations

import json
from pathlib import Path


def both(prefix: str, args: list[str]) -> dict:
    """text and --json variants of one call"""
    return {f"{prefix}_text": args, f"{prefix}_json": args + ["--json-legacy"]}


H2O, O2, ACE, BENZ = "{ex}/H2O.fch", "{ex}/O2.fch", "{ex}/acetic_acid.wfn", "{ex}/benzene.fch"
T1 = ["--nthreads", "1"]

# ---- batch 2: charge, orbcomp, bondorder, chgint
M4_B2: dict = {}
for m in (1, 2, 5, 6, 7, 8, 9, 10, 11, 12, 13, 15, 16, -16, 17, 18, 19, 20, 21, 22, 23, 24):
    M4_B2.update(both(f"charge_m{m}", ["charge", H2O, "--method", str(m), *T1]))
for m in (1, 5, 6, 7, 11, 21):
    M4_B2.update(both(f"charge_open_m{m}", ["charge", O2, "--method", str(m), *T1]))
for m in (1, 10, 11):
    M4_B2[f"charge_wfn_m{m}_text"] = ["charge", ACE, "--method", str(m), *T1]
M4_B2.update({
    "charge_frag_m5_text": ["charge", H2O, "--method", "5", "--frag1", "1", *T1],
    "charge_frag_m5_json": ["charge", H2O, "--method", "5", "--frag1", "1", *T1, "--json-legacy"],
    "charge_frag_open_m5_json": ["charge", O2, "--method", "5", "--frag1", "1", *T1, "--json-legacy"],
    "charge_out_m5": ["charge", H2O, "--method", "5", "--out", "report.txt", *T1],
    "charge_chg_m11": ["charge", H2O, "--method", "11", "--chg", "h2o.chg", *T1],
    "charge_chg_m12": ["charge", H2O, "--method", "12", "--chg", "h2o.chg", *T1],
    "charge_chg_m18": ["charge", H2O, "--method", "18", "--chg", "h2o.chg", *T1],
    "charge_chg_m21": ["charge", H2O, "--method", "21", "--chg", "h2o.chg", *T1],
    "charge_net_m17": ["charge", H2O, "--method", "17", "--net-charge", "-1", *T1],
    "charge_eem_set1_m17": ["charge", H2O, "--method", "17", "--eem-set", "1", *T1],
    "charge_eem_set3_m17_json": ["charge", H2O, "--method", "17", "--eem-set", "3", *T1, "--json-legacy"],
    "charge_qeq2_m24": ["charge", H2O, "--method", "24", "--qeq-variant", "2", *T1],
    "charge_qeq3_m24_json": ["charge", H2O, "--method", "24", "--qeq-variant", "3", *T1, "--json-legacy"],
    "charge_eqeq_m24": ["charge", H2O, "--method", "24", "--eqeq", *T1],
    "charge_atoms_m12": ["charge", H2O, "--method", "12", "--atoms", "1,2", *T1],
    "charge_esptype2_m12": ["charge", H2O, "--method", "12", "--esp-type", "2", *T1],
    "charge_fitradii2_m13": ["charge", H2O, "--method", "13", "--fit-radii", "2", *T1],
    "charge_mk_m13": ["charge", H2O, "--method", "13", "--mk-density", "3", "--mk-layers", "1.4,1.6,1.8", *T1],
    "charge_chelpg_m12": ["charge", H2O, "--method", "12", "--chelpg-spacing", "0.5", "--chelpg-extension", "3", *T1],
    "charge_frag_m12_json": ["charge", H2O, "--method", "12", "--frag1", "1,2", *T1, "--json-legacy"],
    "charge_resp1_m18": ["charge", H2O, "--method", "18", "--resp-one-stage", *T1],
    "charge_respgrid2_m18": ["charge", H2O, "--method", "18", "--resp-grid", "2", *T1],
    "charge_respeqv0_m18_json": ["charge", H2O, "--method", "18", "--resp-eqv", "0", *T1, "--json-legacy"],
    "charge_cmbis_grid_m21": ["charge", H2O, "--method", "21", "--cmbis-grid", "1", *T1],
    "charge_cmbis_con_m21_json": ["charge", H2O, "--method", "21", "--cmbis-constraint", "1", *T1, "--json-legacy"],
    "charge_cmbis_dbl_m21_json": ["charge", H2O, "--method", "21", "--cmbis-dblint", *T1, "--json-legacy"],
    "charge_cmbis_mpl_m21": ["charge", H2O, "--method", "21", "--cmbis-mpl", *T1],
    "charge_cmbis_mpl_m22": ["charge", H2O, "--method", "22", "--cmbis-mpl", "--cmbis-constraint", "1", *T1],
    "charge_atmrad_missing": ["charge", H2O, "--method", "1", "--atmrad", "no_such_dir", *T1],
    "charge_bad_method": ["charge", H2O, "--method", "3", *T1],
    "charge_no_method": ["charge", H2O, *T1],
    "charge_bad_value": ["charge", H2O, "--method", "x", *T1],
    "charge_missing_value": ["charge", H2O, "--method"],
    "charge_benzene_m11": ["charge", BENZ, "--method", "11", *T1],
})
for m in (1, 2, 3, 4, 5, 6, 8, 9, 10):
    M4_B2.update(both(f"orbcomp_m{m}", ["orbcomp", H2O, "--method", str(m), "--orbitals", "1,5", *T1]))
M4_B2.update(both("orbcomp_m100", ["orbcomp", H2O, "--method", "100", *T1]))
M4_B2.update({
    "orbcomp_m100_mloba": ["orbcomp", H2O, "--method", "100", "--mloba", *T1],
    "orbcomp_m100_thr_json": ["orbcomp", H2O, "--method", "100", "--loba-threshold", "60", *T1, "--json-legacy"],
    "orbcomp_m100_frag_json": ["orbcomp", H2O, "--method", "100", "--frag1", "1", *T1, "--json-legacy"],
    "orbcomp_m1_frag1": ["orbcomp", H2O, "--method", "1", "--orbitals", "3", "--frag1", "1", *T1],
    "orbcomp_m1_frag12_json": ["orbcomp", H2O, "--method", "1", "--orbitals", "3,4", "--frag1", "1", "--frag2", "2,3",
                               *T1, "--json-legacy"],
    "orbcomp_m8_frag12": ["orbcomp", H2O, "--method", "8", "--orbitals", "3", "--frag1", "1", "--frag2", "2", *T1],
    "orbcomp_open_m1": ["orbcomp", O2, "--method", "1", "--orbitals", "8,9,20", *T1],
    "orbcomp_open_m10_json": ["orbcomp", O2, "--method", "10", "--orbitals", "8", *T1, "--json-legacy"],
    "orbcomp_wfn_m8": ["orbcomp", ACE, "--method", "8", "--orbitals", "2", *T1],
    "orbcomp_all_m2": ["orbcomp", H2O, "--method", "2", *T1],
    "orbcomp_bad_orbital": ["orbcomp", H2O, "--method", "1", "--orbitals", "99", *T1],
    "orbcomp_bad_method": ["orbcomp", H2O, "--method", "7", "--orbitals", "1", *T1],
})
for m in (1, 2, 3, 4, 5, 6, 7, 8, 10, 11, 20):
    M4_B2.update(both(f"bondorder_m{m}", ["bondorder", H2O, "--method", str(m), *T1]))
M4_B2.update({
    "bondorder_m3_atoms": ["bondorder", H2O, "--method", "3", "--atoms", "1,2,3", *T1],
    "bondorder_m3_atoms_json": ["bondorder", H2O, "--method", "3", "--atoms", "1,2,3", *T1, "--json-legacy"],
    "bondorder_m3_mcbo1": ["bondorder", H2O, "--method", "3", "--atoms", "2,1,3", "--mcbo-type", "1", *T1],
    "bondorder_m1_out": ["bondorder", H2O, "--method", "1", "--out", "bndmat.txt", *T1],
    "bondorder_m7_frag12": ["bondorder", H2O, "--method", "7", "--frag1", "1", "--frag2", "2,3", *T1],
    "bondorder_m10_grid1": ["bondorder", H2O, "--method", "10", "--ibsi-grid", "1", *T1],
    "bondorder_m10_igm2_json": ["bondorder", H2O, "--method", "10", "--ibsi-igm", "2", *T1, "--json-legacy"],
    "bondorder_m20_mode2": ["bondorder", H2O, "--method", "20", "--bod-mode", "2", *T1],
    "bondorder_m20_mode3_json": ["bondorder", H2O, "--method", "20", "--bod-mode", "3", *T1, "--json-legacy"],
    "bondorder_open_m1": ["bondorder", O2, "--method", "1", *T1],
    "bondorder_open_m2_json": ["bondorder", O2, "--method", "2", *T1, "--json-legacy"],
    "bondorder_benzene_m3": ["bondorder", BENZ, "--method", "3", "--atoms", "1,2,3,4,5,6", *T1],
    "bondorder_wfn_m1": ["bondorder", ACE, "--method", "1", *T1],
    "bondorder_bad_method": ["bondorder", H2O, "--method", "9", *T1],
})
M4_B2.update({  # variants that reach the computation (the bare calls above stop at a missing argument)
    "charge_m15_atmrad": ["charge", H2O, "--method", "15", "--atmrad", "{ex}/atmrad", *T1],
    "charge_m15_atmrad_json": ["charge", H2O, "--method", "15", "--atmrad", "{ex}/atmrad", *T1, "--json-legacy"],
    "orbcomp_m10_atmrad": ["orbcomp", H2O, "--method", "10", "--orbitals", "1,5", "--atmrad", "{ex}/atmrad", *T1],
    "orbcomp_m10_atmrad_json": ["orbcomp", H2O, "--method", "10", "--orbitals", "3", "--atmrad", "{ex}/atmrad", *T1,
                                "--json-legacy"],
    "orbcomp_m4_frag12": ["orbcomp", H2O, "--method", "4", "--orbitals", "3,4", "--frag1", "1", "--frag2", "2", *T1],
    "orbcomp_m5_frag12_json": ["orbcomp", H2O, "--method", "5", "--orbitals", "3", "--frag1", "1", "--frag2", "2,3",
                               *T1, "--json-legacy"],
    "orbcomp_m6_frag1": ["orbcomp", H2O, "--method", "6", "--orbitals", "3,5", "--frag1", "2", *T1],
    "orbcomp_m6_frag1_json": ["orbcomp", H2O, "--method", "6", "--orbitals", "3", "--frag1", "2", *T1, "--json-legacy"],
    "bondorder_m2_atoms": ["bondorder", H2O, "--method", "2", "--atoms", "1,2,3", *T1],
    "bondorder_m2_atoms_json": ["bondorder", H2O, "--method", "2", "--atoms", "1,2", *T1, "--json-legacy"],
    "bondorder_m5_atoms": ["bondorder", H2O, "--method", "5", "--atoms", "1,2", *T1],
    "bondorder_m5_atoms_json": ["bondorder", H2O, "--method", "5", "--atoms", "1,2", *T1, "--json-legacy"],
    "bondorder_m6_atoms": ["bondorder", H2O, "--method", "6", "--atoms", "1,2", *T1],
    "bondorder_m6_atoms_json": ["bondorder", H2O, "--method", "6", "--atoms", "1,2", *T1, "--json-legacy"],
    "bondorder_m11_atoms": ["bondorder", BENZ, "--method", "11", "--atoms", "1,2,3,4", *T1],
    "bondorder_m11_atoms_json": ["bondorder", BENZ, "--method", "11", "--atoms", "1,2,3,4", *T1, "--json-legacy"],
    "bondorder_m20_atoms": [["aom", H2O, *T1], ["bondorder", H2O, "--method", "20", "--atoms", "1,2", *T1]],
    "bondorder_m20_atoms_json": [["aom", H2O, *T1],
                                 ["bondorder", H2O, "--method", "20", "--atoms", "1,2", *T1, "--json-legacy"]],
    "bondorder_m20_file": [["aom", H2O, "--out", "my.aom", *T1],
                           ["bondorder", H2O, "--method", "20", "--atoms", "1,3", "--bod-file", "my.aom", *T1]],
    "bondorder_m20_mode2_atoms": ["bondorder", H2O, "--method", "20", "--bod-mode", "2", "--atoms", "1,2", *T1],
    "bondorder_m20_mode4": ["bondorder", H2O, "--method", "20", "--bod-mode", "4", *T1],
    "bondorder_open_m2_atoms_json": ["bondorder", O2, "--method", "2", "--atoms", "1,2", *T1, "--json-legacy"],
})
M4_B2.update(both("chgint", ["chgint", "{ex}/ClF3.chg", "--frag1", "1", "--frag2", "2,3"]))
M4_B2.update({
    "chgint_missing_frag": ["chgint", "{ex}/ClF3.chg", "--frag1", "1"],
    "chgint_missing_file": ["chgint", "no_such.chg", "--frag1", "1", "--frag2", "2"],
})

# ---- batch 3: gridproc, weak, igm, topo, basin, surface (generated by make_golden_m4_b3.py from the P4-R runners)
_B3 = Path(__file__).resolve().parent / "golden_m4_b3.json"
M4_B3: dict = json.loads(_B3.read_text()) if _B3.exists() else {}

# ---- batch 4: geom, modwfn, adndp, cda, cdft, etsnocv, other (generated by make_golden_m4_b4.py from the P6-R cases)
_B4 = Path(__file__).resolve().parent / "golden_m4_b4.json"
M4_B4 = json.loads(_B4.read_text()) if _B4.exists() else {}

# ---- batch 5: export, scfmon, aom, intgrid, line, plane, grid, aigm, anci, vdwpot, fuzzy, nbo, point-report
_B5 = Path(__file__).resolve().parent / "golden_m4_b5.json"
M4_B5: dict = json.loads(_B5.read_text()) if _B5.exists() else {}

SETS = {"m4_b2": M4_B2, "m4_b3": M4_B3, "m4_b4": M4_B4, "m4_b5": M4_B5}
