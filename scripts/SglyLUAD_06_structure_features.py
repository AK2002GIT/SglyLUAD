# SglyLUAD_06_structure_features.py   (written 2026-10-25)
#
# PRE-SPECIFICATION (2026-10-25). Fixed: decisions 1A (GENCODE v42 protein FASTA, mapping by sequence),
# 2 (direction: higher score = ordered AND exposed; applied in script 07, not here), 3A (3D distance), 4A (UniProt only for domains), language A (Python).
# Written before any site was mapped and before any structure feature was looked at. No p-value, fold change or site FDR is read by this script.
#
# 1. Inputs (md5 checked in every section, the script stops on a mismatch): 02_site_table.tsv; data/raw/gencode.v42.pc_translations.fa.gz;
#    SqnPAN files P2_04_alphafold_use.tsv, P2_04_alphafold_index.tsv, P2_07_residues.tsv.gz, UniProt stream.gz and uniprot_2026_03_features_stream.gz.
# 2. Mapping a Notebook site (ENSP, position p) to UniProt. E = Ensembl protein sequence from the GENCODE file; E[p] must be N.
#    Candidates: UniProt entries whose Ensembl column lists the ENST of that ENSP (versions ignored). If there is none, entries whose primary gene name equals
#    the site table gene symbol. For each candidate U (UniProt sequence): if E == U the position is unchanged; otherwise a window of 15 residues of E around p
#    (7 each side, shorter at the ends) must occur exactly once in U and the position moves with it. The mapped position must be N-X-S/T (X not P) in U.
#    Exactly one candidate must succeed, otherwise the site is dropped with a reason (ensp_not_in_gencode, ensembl_residue_not_N, no_uniprot_candidate,
#    window_not_found, window_not_unique, sequon_failed, ambiguous_candidates). Sites on proteins with AlphaFold status excluded_sequence_differs (41 proteins,
#    rule 1A) or no_model are dropped and counted (af_excluded_sequence_differs, af_no_model). All dropped sites stay in the table with their reason.
# 3. Features for ALL sites of the site table (not only the testable ones):
#    plddt, rsa, terminal, fragment, cut_distance: read from P2_07_residues.tsv.gz at the mapped UniProt position (rule 2A chose the fragment there).
#    in_domain: 1 if the position is inside a UniProt DOMAIN range (Domain [FT]); topology and transmembrane ranges do not count. Records with an unknown
#    boundary ("?") are skipped and counted; a hit on a range with a "<" or ">" boundary sets domain_boundary_uncertain.
#    dist_nearest_site: 3D distance in Angstrom between the C-alpha of the Asn and the C-alpha of the nearest residue of an active site (ACT_SITE),
#    binding site (BINDING, every residue of a range) or disulfide bond (DISULFID, the two bonded residues, not the stretch between them), in the AlphaFold
#    model (fragment) used for the Asn. Residues outside that fragment are not usable. No annotated site at all: NA with flag no_annotated_site;
#    annotated sites but none inside the fragment: NA with flag sites_outside_model.
# 4. This script builds no composite score and no ranking. The composite, the direction (decision 2) and the rule for missing distances are written in the
#    pre-specification of script 07 before any association is looked at (proposal: neutral middle rank plus a sensitivity score without feature 4).
# 5. Gates fixed now (details fixed before any data): section 1 stops if fewer than 95% of the sites have their ENSP in the GENCODE file, or if fewer than
#    98% of those have N at the stated position; section 3 needs: every mapped site N-X-S/T in UniProt (0 failures), no mismatch between the P2_07 row and the
#    mapping (0), ENST route and gene-symbol route agreeing in at least 95% of sites where both give candidates, and an independent recomputation of
#    200 random mapped sites (seed 20800000 twice, 20900000 once) with 0 disagreements: position (difflib on a 31-residue window), pLDDT and C-alpha
#    coordinates (from the PDB-format model, a different file format), relative exposure (Shrake-Rupley again), domain and functional-site sets (regex);
#    at least 90% of the 200 must be checkable by the position method. The verdict file data/processed/06_checks_verdict.txt must say PASSED before script 07 reads the table.
#
# Sections: python SglyLUAD_06_structure_features.py 1   (inputs, structure facts, synthetic tests, timing)
#           python SglyLUAD_06_structure_features.py 2   (mapping, features, table)
#           python SglyLUAD_06_structure_features.py 3   (checks and verdict)
#           python SglyLUAD_06_structure_features.py all (the three in order, stops at the first section that does not pass)
# Logs: results/logs/06_section<k>_<name>.txt. Table: data/processed/06_site_structure_features.tsv.
import os, sys, re, csv, gzip, time, random, hashlib, difflib, traceback, collections
import numpy as np

SCRIPTS = os.path.dirname(os.path.abspath(__file__))
PAPER1 = os.path.dirname(SCRIPTS)
PAPER2 = os.environ.get("SQNPAN_ROOT", os.path.join(os.path.dirname(PAPER1), "SqnPAN"))   # SqnPAN code folder (doi 10.5281/zenodo.24184204), see README.md
sys.path.insert(0, os.path.join(PAPER2, "scripts"))
import SqnPAN_04_alphafold_helpers as AF
import SqnPAN_05_helpers as H
import SqnPAN_07_helpers as P7

PROC = os.path.join(PAPER1, "data", "processed")
RAW = os.path.join(PAPER1, "data", "raw")
P2PROC = os.path.join(PAPER2, "data", "processed")
H.LOGS = os.path.join(PAPER1, "results", "logs")      # the SqnPAN Log class writes to H.LOGS

SEED_A = 20800000     # section 1 sample, section 3 run 1 and run 2
SEED_B = 20900000     # section 3 run 3
OLD_SEEDS = [20261021, 20261022, 20300000, 20400000, 20500000, 20600000, 20700000]
WINDOW = 7
N_RECHECK = 200
GATE_ENSP = 0.95
GATE_N = 0.98
GATE_ROUTE = 0.95
GATE_CHECKABLE = 0.90
TAR_BYTES = 5177506304

INPUTS = [
    ("site table", os.path.join(PROC, "02_site_table.tsv"), "d695fdd006f2cffb35641c62634f72ac"),
    ("GENCODE v42 translations", os.path.join(RAW, "gencode.v42.pc_translations.fa.gz"), "2b83b9c1751f60a7cc3ad499973a80af"),
    ("AlphaFold use table", H.USE_TSV, "bc009789438ac60310524d4ef3e6f901"),
    ("AlphaFold index", AF.INDEX_PATH, "b674fa1d5c67da8bbfa5145f30ebadf1"),
    ("P2_07 residues", os.path.join(P2PROC, "P2_07_residues.tsv.gz"), "9681c55c6f177dd128ad9ab64fec12fd"),
    ("UniProt main table", H.UNIPROT_MAIN, "af9af22f1e6eea80e96751c93c9da2b3"),
    ("UniProt features table", H.UNIPROT_FEAT, "bf26668a884779609e7c1fe46bb6aec4"),
]
TABLE = os.path.join(PROC, "06_site_structure_features.tsv")
STATS = os.path.join(PROC, "06_section2_stats.tsv")
VERDICT = os.path.join(PROC, "06_checks_verdict.txt")
COLS = ["site_id", "ensp", "gene", "site_ens", "status", "drop_reason", "route", "uniprot", "uniprot_pos", "map_how", "enst_isoform_noncanonical",
        "n_candidates", "fragment", "n_fragments", "fragment_model", "terminal", "cut_distance", "plddt", "rsa", "in_domain", "domain_boundary_uncertain",
        "n_func_annotated", "n_func_in_model", "dist_nearest_site", "nearest_site_class", "func_flag"]
CLASS = {"ACT_SITE": "active", "BINDING": "binding", "DISULFID": "disulfide"}
RANK = {"window_not_found": 1, "window_not_unique": 2, "sequon_failed": 3}

# ---------------------------------------------------------------- small functions (tested in section 1 on synthetic data)
def occurrences(w, s):
    out = []; i = s.find(w)
    while i != -1:
        out.append(i); i = s.find(w, i + 1)
    return out

def map_one(E, p, U):
    """E = Ensembl protein sequence, p = 1-based site, U = UniProt sequence. Returns (q, how) or (None, reason)."""
    if E == U:
        q, how = p, "identical"
    else:
        a = max(0, p - 1 - WINDOW); b = min(len(E), p + WINDOW)
        occ = occurrences(E[a:b], U)
        if not occ: return None, "window_not_found"
        if len(occ) > 1: return None, "window_not_unique"
        q, how = occ[0] + (p - 1 - a) + 1, "window"
    if H.sequon_status(U, q) != "N-X-S/T": return None, "sequon_failed"
    return q, how

def parse_annotations(feat):
    """Domain ranges and functional-site residues of one protein from the second UniProt table row."""
    dom = []; func = {}; unc_func = 0; unc_dom = 0
    for rec in H.parse_features(feat.get("Domain [FT]", "")):
        if rec["key"] != "DOMAIN": continue
        if rec["start"] is None or rec["end"] is None: unc_dom += 1; continue
        dom.append((rec["start"], rec["end"], bool(rec["uncertain"])))
    for col, key, mode in (("Active site", "ACT_SITE", "range"), ("Binding site", "BINDING", "range"), ("Disulfide bond", "DISULFID", "ends")):
        for rec in H.parse_features(feat.get(col, "")):
            if rec["key"] != key: continue
            s, e = rec["start"], rec["end"]
            if s is None or e is None: unc_func += 1; continue
            for r in (range(s, e + 1) if mode == "range" else sorted({s, e})):
                func.setdefault(r, CLASS[key])
    return dom, func, unc_func, unc_dom

def in_domain(dom, q):
    hit = [u for (s, e, u) in dom if s <= q <= e]
    return (1 if hit else 0), (1 if any(hit) else 0)

def ca_coords(text):
    """(align_begin, {UniProt position: (x, y, z)}) of the C-alpha atoms of one AlphaFold mmCIF."""
    lines = text.split("\n")
    begin = int(AF._cif_value(lines, "_ma_target_ref_db_details.seq_db_align_begin"))
    cols = []; ix = None; out = {}
    for l in lines:
        if l.startswith("_atom_site."):
            cols.append(l.split()[0][len("_atom_site."):]); continue
        if l.startswith("ATOM"):
            if ix is None:
                ix = [cols.index(k) for k in ("label_atom_id", "label_seq_id", "Cartn_x", "Cartn_y", "Cartn_z")]
            v = l.split()
            if v[ix[0]].strip('"') == "CA":
                out[begin + int(v[ix[1]]) - 1] = (float(v[ix[2]]), float(v[ix[3]]), float(v[ix[4]]))
    return begin, out

def nearest_site(q, ca, func):
    """((distance, class, residue) or None, number of annotated residues present in the model)."""
    if q not in ca: return None, 0
    x = np.array(ca[q]); best = None; n_in = 0
    for r in sorted(func):
        if r in ca:
            n_in += 1
            d = float(np.linalg.norm(x - np.array(ca[r])))
            if best is None or d < best[0] - 1e-12: best = (d, func[r], r)
    return best, n_in

def md5_ok(log, check_tar=False):
    ok = True
    for name, path, want in INPUTS:
        if not os.path.exists(path): log(f"MISSING: {name}: {path}"); ok = False; continue
        got = H.md5_file(path); good = (got == want)
        log(f"md5 {'OK ' if good else 'BAD'} {name}: {got}" + ("" if good else f" (expected {want})")); ok = ok and good
    if check_tar:
        sz = os.path.getsize(AF.TAR_PATH); log(f"AlphaFold tar size {sz} ({'OK' if sz == TAR_BYTES else 'BAD, expected ' + str(TAR_BYTES)})"); ok = ok and sz == TAR_BYTES
    return ok

def load_sites():
    out = []
    with open(os.path.join(PROC, "02_site_table.tsv"), newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            out.append({"site_id": r["site_id"], "ensp": r["protein"], "gene": r["gene"], "site": int(r["site"])})
    return out

def load_gencode():
    """{ENSP without version: dict(enst, symbol, seq)} and a stats dict."""
    out = {}; st = {"records": 0, "duplicates": 0, "dup_seq_differs": 0, "length_mismatch": 0, "bad_header": 0}
    def store(parts, seq):
        st["records"] += 1
        if len(parts) < 8: st["bad_header"] += 1; return
        key = parts[0].split(".")[0]
        if parts[7].isdigit() and int(parts[7]) != len(seq): st["length_mismatch"] += 1
        if key in out:
            st["duplicates"] += 1
            if out[key]["seq"] != seq: st["dup_seq_differs"] += 1
            return
        out[key] = {"enst": parts[1].split(".")[0], "symbol": parts[6], "seq": seq}
    parts = None; buf = []
    with gzip.open(os.path.join(RAW, "gencode.v42.pc_translations.fa.gz"), "rt") as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if parts is not None: store(parts, "".join(buf))
                parts = line[1:].split("|"); buf = []
            else: buf.append(line.strip())
    if parts is not None: store(parts, "".join(buf))
    return out, st

ENST_RE = re.compile(r"^(ENST\d+)(?:\.\d+)?\s*(?:\[([^\]]*)\])?$")
def build_routes(up):
    enst = collections.defaultdict(list); gene = collections.defaultdict(list); bad = 0
    for acc, d in up.items():
        for tok in d["ensembl"].split(";"):
            tok = tok.strip()
            if not tok: continue
            m = ENST_RE.match(tok)
            if not m: bad += 1; continue
            enst[m.group(1)].append((acc, m.group(2) or ""))
        if d["gene"]: gene[d["gene"]].append(acc)
    return enst, gene, bad

def load_use_status():
    out = {}
    with open(H.USE_TSV, newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"): out[r["accession"]] = r["status"]
    return out

def is_canonical_tag(t):
    return t == "" or any(x.strip().endswith("-1") for x in t.split(","))

def run(k, name, fn):
    log = H.Log("06", k, name); ok = False
    try:
        ok = bool(fn(log))
    except Exception:
        log("ERROR:"); log(traceback.format_exc()); ok = False
    finally:
        log.close()
    return ok

# ---------------------------------------------------------------- synthetic tests
def synthetic_tests(log):
    res = []
    def check(name, cond):
        res.append(bool(cond)); log(f"  synthetic test {name}: {'ok' if cond else 'FAILED'}")
    U = "ACDEFGHIKL" + "MKNASTWYVR" + "QQPPLLGGHH" + "NVTSSAAKKD"      # sequons N13 (NAS) and N31 (NVT)
    check("sequence layout", U[12] == "N" and U[30] == "N")
    check("identical", map_one(U, 13, U) == (13, "identical"))
    check("window moved by 3 residues", map_one("QQQ" + U, 16, U) == (13, "window"))
    check("window not found", map_one(U[:9] + "W" + U[10:], 13, U) == (None, "window_not_found"))
    U4 = "ACDEFGHIKLMKNASTWYV" * 3
    check("window not unique", map_one(U4 + "X", 13, U4) == (None, "window_not_unique"))
    U5 = "ACDEFGHIKLMKNAAWYVRQQ"
    check("sequon failed", map_one(U5, 13, U5) == (None, "sequon_failed"))
    feat = {"Domain [FT]": 'DOMAIN 10..20; /note="A"; /evidence="ECO:0000255"; DOMAIN 30..>50; /note="B"; DOMAIN ?..70; /note="C"',
            "Active site": 'ACT_SITE 8; /note="X"', "Binding site": 'BINDING 5..7; /ligand="Zn"; BINDING 100; /ligand="Y"',
            "Disulfide bond": 'DISULFID 3..9; /evidence="ECO:0000255"; DISULFID 12'}
    dom, func, uf, ud = parse_annotations(feat)
    check("domain records", dom == [(10, 20, False), (30, 50, True)] and ud == 1)
    check("functional residues", sorted(func) == [3, 5, 6, 7, 8, 9, 12, 100] and uf == 0)
    check("disulfide is two residues, not a stretch", 4 not in func and 3 in func and 9 in func)
    check("classes", func[8] == "active" and func[5] == "binding" and func[3] == "disulfide")
    check("in_domain inside", in_domain(dom, 15) == (1, 0))
    check("in_domain outside", in_domain(dom, 21) == (0, 0))
    check("in_domain uncertain boundary", in_domain(dom, 40) == (1, 1))
    cif = ("data_test\n_ma_target_ref_db_details.seq_db_align_begin 5\nloop_\n_atom_site.group_PDB\n_atom_site.label_atom_id\n_atom_site.label_seq_id\n"
           "_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\nATOM N 1 9.0 9.0 9.0\nATOM CA 1 0.0 0.0 0.0\nATOM CA 2 3.0 4.0 0.0\n"
           "ATOM CA 3 10.0 0.0 0.0\n#\n")
    begin, ca = ca_coords(cif)
    check("ca_coords", begin == 5 and sorted(ca) == [5, 6, 7] and ca[6] == (3.0, 4.0, 0.0))
    best, n_in = nearest_site(5, ca, {6: "binding", 7: "active", 99: "disulfide"})
    check("nearest_site 3-4-5 triangle", best is not None and abs(best[0] - 5.0) < 1e-9 and best[1] == "binding" and best[2] == 6 and n_in == 2)
    check("nearest_site with no usable residue", nearest_site(5, ca, {99: "active"}) == (None, 0))
    ok = all(res); log(f"synthetic tests: {sum(res)} of {len(res)} ok"); return ok

# ---------------------------------------------------------------- section 1
def s1(log):
    log("Section 1: inputs, structure facts (no result values), synthetic tests, timing.")
    gaps = [abs(a - b) for a in (SEED_A, SEED_B) for b in OLD_SEEDS] + [abs(SEED_A - SEED_B)]
    log(f"seed bases {SEED_A}, {SEED_B}; smallest gap to any earlier base or to each other: {min(gaps)} ({'OK' if min(gaps) >= 100000 else 'BAD'})")
    ok = min(gaps) >= 100000
    ok = md5_ok(log, check_tar=True) and ok
    for nm in ("P2_04_alphafold_models.tsv", "P2_04_alphafold_sequences.tsv"):
        log(f"md5 (recorded, not compared) {nm}: {H.md5_file(os.path.join(P2PROC, nm))}")
    if not ok: log("STOP: input check failed."); return False
    t0 = time.time()
    sites = load_sites(); gc, gst = load_gencode(); up = H.load_uniprot_main(); enst_map, gene_map, bad = build_routes(up); status = load_use_status()
    log(f"site table: {len(sites)} sites, {len(set(s['ensp'] for s in sites))} ENSP, {len(set(s['gene'] for s in sites))} gene symbols")
    log(f"GENCODE file: {gst['records']} records, {len(gc)} unique ENSP, duplicates {gst['duplicates']} (sequence differs in {gst['dup_seq_differs']}), "
        f"header length differs from sequence length in {gst['length_mismatch']}, bad headers {gst['bad_header']}")
    log(f"UniProt main: {len(up)} entries; ENST tokens not parsed {bad}; ENST with at least one entry {len(enst_map)}; primary gene names {len(gene_map)}")
    log("AlphaFold status counts: " + ", ".join(f"{k} {v}" for k, v in sorted(collections.Counter(status.values()).items())))
    found = [s for s in sites if s["ensp"] in gc]
    n_at = sum(1 for s in found if 1 <= s["site"] <= len(gc[s["ensp"]]["seq"]) and gc[s["ensp"]]["seq"][s["site"] - 1] == "N")
    n_prev = sum(1 for s in found if 2 <= s["site"] <= len(gc[s["ensp"]]["seq"]) + 1 and gc[s["ensp"]]["seq"][s["site"] - 2] == "N")
    n_next = sum(1 for s in found if s["site"] < len(gc[s["ensp"]]["seq"]) and gc[s["ensp"]]["seq"][s["site"]] == "N")
    n_sq = sum(1 for s in found if H.sequon_status(gc[s["ensp"]]["seq"], s["site"]) == "N-X-S/T")
    r_found = len(found) / len(sites); r_n = n_at / max(1, len(found))
    log(f"sites with ENSP in the GENCODE file: {len(found)} of {len(sites)} ({100*r_found:.2f}%)  [gate: >= {100*GATE_ENSP:.0f}%]")
    log(f"  of these, N at the stated position: {n_at} ({100*r_n:.2f}%)  [gate: >= {100*GATE_N:.0f}%]; N one before: {n_prev}; N one after: {n_next}; N-X-S/T on the Ensembl protein: {n_sq}")
    c1 = c2 = both = none = 0; cand_acc = set()
    for s in found:
        a = sorted({x for x, _ in enst_map.get(gc[s["ensp"]]["enst"], [])}); b = gene_map.get(s["gene"], [])
        c1 += bool(a); c2 += bool(b); both += bool(a and b); none += (not a and not b)
        if a: cand_acc.update(a)
        elif b: cand_acc.update(b)
    log(f"candidates among the found sites: ENST route {c1}, gene-symbol route {c2}, both {both}, neither {none}; distinct candidate accessions {len(cand_acc)}")
    log("synthetic tests:")
    ok = synthetic_tests(log) and ok
    ctx = P7.Ctx(); U = ctx.U
    rng = random.Random(SEED_A)
    big = sorted(ctx.use, key=lambda a: -ctx.use[a][1])[:3]
    smp = big + rng.sample(sorted(ctx.use), 5)
    tr = []; tm = []
    for acc in smp:
        nfr = ctx.use[acc][2]; t1 = time.time()
        text = AF.read_model(ctx.fh, ctx.idx, acc, 1, "cif"); begin, ca = ca_coords(text); tr.append(time.time() - t1)
        t2 = time.time(); P7.model_features(text, U); tm.append(time.time() - t2)
        log(f"  timing {acc} length {ctx.use[acc][1]} fragments {nfr}: read + C-alpha {tr[-1]:.2f} s, exposure recomputation of fragment 1 {tm[-1]:.2f} s")
    ctx.close()
    log(f"timing guess for section 2 (read + C-alpha, mean {np.mean(tr):.2f} s per model, about {len(cand_acc)} proteins): {np.mean(tr)*len(cand_acc)/60:.1f} min plus about 1 min for the P2_07 table pass; "
        f"section 3 exposure recomputation (mean {np.mean(tm):.2f} s per model, up to about 400 models): up to {np.mean(tm)*400/60:.1f} min. These are guesses from 8 proteins.")
    if r_found < GATE_ENSP: log("STOP: too few sites found in the GENCODE file; the release or the ID format needs a decision."); ok = False
    if r_n < GATE_N: log("STOP: the stated positions do not hold N in the Ensembl proteins; the numbering needs a decision."); ok = False
    log("SECTION 1 VERDICT: " + ("PASSED" if ok else "STOPPED"))
    log(f"section 1 time {time.time()-t0:.1f} s")
    return ok

# ---------------------------------------------------------------- section 2
def map_all(sites, gc, up, enst_map, gene_map, status):
    rows = []; agree = [0, 0]
    for s in sites:
        r = {c: "NA" for c in COLS}
        r.update(site_id=s["site_id"], ensp=s["ensp"], gene=s["gene"], site_ens=s["site"], status="dropped")
        rows.append(r)
        g = gc.get(s["ensp"])
        if g is None: r["drop_reason"] = "ensp_not_in_gencode"; continue
        E = g["seq"]; p = s["site"]
        if p < 1 or p > len(E) or E[p - 1] != "N": r["drop_reason"] = "ensembl_residue_not_N"; continue
        c1 = sorted({a for a, _ in enst_map.get(g["enst"], [])}); c2 = sorted(gene_map.get(s["gene"], []))
        if c1 and c2: agree[1] += 1; agree[0] += bool(set(c1) & set(c2))
        if c1: cands, r["route"] = c1, "enst"
        elif c2: cands, r["route"] = c2, "gene"
        else: r["route"] = "none"; r["drop_reason"] = "no_uniprot_candidate"; continue
        r["n_candidates"] = len(cands)
        ok = {}; worst = 0; reason = None
        for a in cands:
            q, how = map_one(E, p, up[a]["seq"])
            if q is None:
                if RANK[how] > worst: worst, reason = RANK[how], how
            else: ok[a] = (q, how)
        if not ok: r["drop_reason"] = reason; continue
        if len(ok) > 1: r["drop_reason"] = "ambiguous_candidates"; continue
        acc, (q, how) = next(iter(ok.items()))
        r.update(uniprot=acc, uniprot_pos=q, map_how=how)
        if r["route"] == "enst":
            tags = [t for a, t in enst_map[g["enst"]] if a == acc]
            r["enst_isoform_noncanonical"] = int(bool(tags) and not any(is_canonical_tag(t) for t in tags))
        st = status.get(acc)
        if st != "use": r["drop_reason"] = "af_" + (st or "not_in_use_table"); continue
        r["status"] = "mapped"
    return rows, agree

def load_residue_rows(need):
    out = {}
    with gzip.open(os.path.join(P2PROC, "P2_07_residues.tsv.gz"), "rt", encoding="utf-8") as f:
        header = f.readline().rstrip("\n").split("\t")
        if header != P7.TABLE_HEADER: raise ValueError(f"unexpected P2_07 header {header}")
        for line in f:
            acc = line.split("\t", 1)[0]; s = need.get(acc)
            if s is None: continue
            v = line.rstrip("\n").split("\t")
            if int(v[1]) in s: out[(acc, int(v[1]))] = v
    return out

def add_features(rows, ctx, resid, ft, log):
    by_acc = collections.defaultdict(list)
    for r in rows:
        if r["status"] == "mapped": by_acc[r["uniprot"]].append(r)
    t0 = time.time(); cnt = collections.Counter()
    for n, acc in enumerate(sorted(by_acc), 1):
        gene, L, nfrag = ctx.use[acc]; ranges = sorted(ctx.ranges[acc]); seqU = ctx.seqs[acc]
        dom, func, unc_func, unc_dom = parse_annotations(ft[acc]); cnt["uncertain_func_records_skipped"] += unc_func; cnt["uncertain_domain_records_skipped"] += unc_dom
        cache = {}
        for r in by_acc[acc]:
            q = int(r["uniprot_pos"]); flags = []
            v = resid.get((acc, q)); fr = 1 if nfrag == 1 else AF.choose_fragment(ranges, q, L)
            if v is None or fr is None:
                r["status"] = "dropped"; r["drop_reason"] = "no_residue_row"; continue
            if v[2] != "N" or seqU[q - 1] != "N" or int(v[6]) != fr: flags.append("p2_07_mismatch")
            r.update(fragment=fr, n_fragments=nfrag, fragment_model=int(nfrag > 1), terminal=v[8], cut_distance=(v[9] or "NA"), plddt=v[3], rsa=(v[5] or "NA"))
            r["in_domain"], r["domain_boundary_uncertain"] = in_domain(dom, q)
            r["n_func_annotated"] = len(func)
            if fr not in cache: cache[fr] = ca_coords(AF.read_model(ctx.fh, ctx.idx, acc, fr, "cif"))
            begin, ca = cache[fr]
            best, n_in = nearest_site(q, ca, func); r["n_func_in_model"] = n_in
            if best is not None: r["dist_nearest_site"] = f"{best[0]:.2f}"; r["nearest_site_class"] = best[1]
            if q not in ca: flags.append("asn_ca_missing")
            if not func: flags.append("no_annotated_site")
            elif n_in == 0: flags.append("sites_outside_model")
            r["func_flag"] = ";".join(flags) or "none"
        if n % 500 == 0 or n == len(by_acc): log(f"  progress: {n} of {len(by_acc)} proteins, {time.time()-t0:.0f} s")
    return cnt

def s2(log):
    t0 = time.time()
    log("Section 2: mapping, features, table. Reads no p-value, fold change or site FDR.")
    if not md5_ok(log, check_tar=True): log("STOP: input check failed."); return False
    sites = load_sites(); gc, gst = load_gencode(); up = H.load_uniprot_main(); ft = H.load_uniprot_features()
    enst_map, gene_map, bad = build_routes(up); status = load_use_status(); ctx = P7.Ctx()
    rows, agree = map_all(sites, gc, up, enst_map, gene_map, status)
    log(f"sites {len(rows)}; mapped to a UniProt position with an AlphaFold model so far: {sum(r['status']=='mapped' for r in rows)}")
    need = collections.defaultdict(set)
    for r in rows:
        if r["status"] == "mapped": need[r["uniprot"]].add(int(r["uniprot_pos"]))
    log(f"reading P2_07_residues.tsv.gz for {sum(len(v) for v in need.values())} positions in {len(need)} proteins")
    t1 = time.time(); resid = load_residue_rows(need); log(f"  P2_07 pass {time.time()-t1:.0f} s, rows found {len(resid)}")
    cnt = add_features(rows, ctx, resid, ft, log); ctx.close()
    tmp = TABLE + ".tmp"
    with open(tmp, "w", newline="", encoding="utf-8") as o:
        o.write("\t".join(COLS) + "\n")
        for r in rows: o.write("\t".join(str(r[c]) for c in COLS) + "\n")
    os.replace(tmp, TABLE); md = H.md5_file(TABLE)
    mp = [r for r in rows if r["status"] == "mapped"]
    log(f"TABLE {TABLE}: {len(rows)} rows, md5 {md}")
    log("status and reasons: " + ", ".join(f"{k} {v}" for k, v in sorted(collections.Counter(r["status"] + ":" + str(r["drop_reason"]) for r in rows).items())))
    log("route among all sites: " + ", ".join(f"{k} {v}" for k, v in sorted(collections.Counter(r["route"] for r in rows).items())))
    log("mapping type among mapped: " + ", ".join(f"{k} {v}" for k, v in sorted(collections.Counter(r["map_how"] for r in mp).items())))
    log(f"mapped sites whose ENST points to a non-canonical isoform: {sum(1 for r in mp if r['enst_isoform_noncanonical']==1)}")
    log(f"route agreement (sites where both routes give candidates): {agree[0]} of {agree[1]}")
    log(f"mapped sites: {len(mp)}; in fragment models {sum(int(r['fragment_model']) for r in mp)}; terminal {sum(int(r['terminal']) for r in mp)}; "
        f"flags: " + ", ".join(f"{k} {v}" for k, v in sorted(collections.Counter(r['func_flag'] for r in mp).items())))
    log(f"annotation records skipped (unknown boundary): {dict(cnt)}")
    pl = np.array([float(r["plddt"]) for r in mp]); rs = np.array([float(r["rsa"]) for r in mp if r["rsa"] != "NA"]); ds = np.array([float(r["dist_nearest_site"]) for r in mp if r["dist_nearest_site"] != "NA"])
    log(f"pooled feature summary (all mapped sites, no outcome used): pLDDT median {np.median(pl):.1f}, share >= 70 {100*np.mean(pl>=70):.1f}%; rsa median {np.median(rs):.3f} "
        f"(n {len(rs)}); in_domain {100*np.mean([int(r['in_domain']) for r in mp]):.1f}%; distance available {len(ds)} (median {np.median(ds):.1f} A)")
    with open(STATS, "w") as o:
        for k, v in (("table_md5", md), ("agree_n", agree[0]), ("agree_d", agree[1]), ("rows", len(rows)), ("mapped", len(mp))): o.write(f"{k}\t{v}\n")
    log(f"section 2 time {time.time()-t0:.1f} s")
    return True

# ---------------------------------------------------------------- section 3 (independent recomputation)
def indep_map(E, p, U):
    if E == U: return p
    a = max(0, p - 1 - 15); b = min(len(E), p + 15)
    i = p - 1 - a
    for blk in difflib.SequenceMatcher(None, E[a:b], U, autojunk=False).get_matching_blocks():
        if blk.a <= i < blk.a + blk.size: return blk.b + (i - blk.a) + 1
    return None

def pdb_ca(text, begin):
    xyz = {}; pl = {}
    for l in text.split("\n"):
        if l.startswith("ATOM") and l[12:16].strip() == "CA":
            r = begin + int(l[22:26]) - 1
            xyz[r] = (float(l[30:38]), float(l[38:46]), float(l[46:54])); pl[r] = float(l[60:66])
    return xyz, pl

def indep_annotations(f):
    dom = [(int(a), int(b)) for a, b in re.findall(r"DOMAIN\s+[<>?]?(\d+)\.\.[<>?]?(\d+)", f.get("Domain [FT]", ""))]
    res = set()
    for col, key in (("Active site", "ACT_SITE"), ("Binding site", "BINDING")):
        for a, b in re.findall(key + r"\s+[<>?]?(\d+)(?:\.\.[<>?]?(\d+))?", f.get(col, "")):
            res.update(range(int(a), int(b) + 1) if b else [int(a)])
    for a, b in re.findall(r"DISULFID\s+[<>?]?(\d+)(?:\.\.[<>?]?(\d+))?", f.get("Disulfide bond", "")):
        res.add(int(a))
        if b: res.add(int(b))
    return dom, res

def s3(log):
    t0 = time.time()
    log("Section 3: checks on the table and independent recomputation of 200 random mapped sites.")
    if not md5_ok(log, check_tar=True): log("STOP: input check failed."); return False
    with open(TABLE, newline="") as f: rows = list(csv.DictReader(f, delimiter="\t"))
    stats = dict(l.rstrip("\n").split("\t") for l in open(STATS))
    mp = [r for r in rows if r["status"] == "mapped"]; res = []
    def add(name, ok, text): res.append((name, ok)); log(f"CHECK {name}: {'PASSED' if ok else 'FAILED'}  {text}")
    md = H.md5_file(TABLE); add("table md5 equals section 2", md == stats["table_md5"], f"{md}")
    add("row count equals the site table", len(rows) == int(stats["rows"]) == len(load_sites()), f"{len(rows)} rows")
    gc, _ = load_gencode(); up = H.load_uniprot_main(); ft = H.load_uniprot_features()
    bad = [r["site_id"] for r in mp if up[r["uniprot"]]["seq"][int(r["uniprot_pos"]) - 1] != "N" or H.sequon_status(up[r["uniprot"]]["seq"], int(r["uniprot_pos"])) != "N-X-S/T"]
    add("every mapped site is N-X-S/T in UniProt", not bad, f"{len(mp)} sites, failures {len(bad)} {bad[:5]}")
    mis = [r["site_id"] for r in mp if "p2_07_mismatch" in r["func_flag"] or "asn_ca_missing" in r["func_flag"]]
    add("P2_07 row, fragment and C-alpha agree with the mapping", not mis, f"failures {len(mis)} {mis[:5]}")
    ad, ar = int(stats["agree_n"]), int(stats["agree_d"]); share = ad / ar if ar else 0.0
    add("ENST route and gene-symbol route agree", share >= GATE_ROUTE, f"{ad} of {ar} ({100*share:.2f}%), gate >= {100*GATE_ROUTE:.0f}%")
    # seeds: same seed twice gives the same sample, other seed another one, bases far apart
    ids = sorted(r["site_id"] for r in mp)
    s1_ = random.Random(SEED_A).sample(ids, min(N_RECHECK, len(ids))); s2_ = random.Random(SEED_A).sample(ids, min(N_RECHECK, len(ids))); s3_ = random.Random(SEED_B).sample(ids, min(N_RECHECK, len(ids)))
    gaps = [abs(a - b) for a in (SEED_A, SEED_B) for b in OLD_SEEDS] + [abs(SEED_A - SEED_B)]
    add("seeds", s1_ == s2_ and s1_ != s3_ and min(gaps) >= 100000, f"run 1 equals run 2: {s1_ == s2_}; seed {SEED_B} sample shares {len(set(s1_) & set(s3_))} sites with seed {SEED_A}; smallest base gap {min(gaps)}")
    byid = {r["site_id"]: r for r in mp}; ctx = P7.Ctx(); U = ctx.U; cache = {}
    fails = collections.Counter(); detail = []; checkable = collections.defaultdict(lambda: [0, 0])
    union = sorted(set(s1_) | set(s3_)); outcome = {}
    for n, sid in enumerate(union, 1):
        r = byid[sid]; acc = r["uniprot"]; q = int(r["uniprot_pos"]); fr = int(r["fragment"]); p = int(r["site_ens"]); E = gc[r["ensp"]]["seq"]; probs = []
        qi = indep_map(E, p, up[acc]["seq"]); chk = qi is not None
        if chk and qi != q: probs.append(f"position {q} vs {qi}")
        begin = [b for (f_, b, e) in ctx.ranges[acc] if f_ == fr][0]
        xyz, pl = pdb_ca(AF.read_model(ctx.fh, ctx.idx, acc, fr, "pdb"), begin)
        if q not in pl or abs(pl[q] - float(r["plddt"])) > 0.011: probs.append(f"pLDDT table {r['plddt']} vs pdb {pl.get(q)}")
        dom, res_set = indep_annotations(ft[acc])
        if int(r["in_domain"]) != int(any(a <= q <= b for a, b in dom)): probs.append("domain")
        if int(r["n_func_annotated"]) != len(res_set): probs.append(f"functional residues {r['n_func_annotated']} vs {len(res_set)}")
        ds = [float(np.linalg.norm(np.array(xyz[q]) - np.array(xyz[x]))) for x in sorted(res_set) if x in xyz and q in xyz]
        if r["dist_nearest_site"] == "NA":
            if ds: probs.append(f"distance NA in table, {min(ds):.2f} recomputed")
        elif not ds or abs(min(ds) - float(r["dist_nearest_site"])) > 0.011: probs.append(f"distance table {r['dist_nearest_site']} vs {min(ds) if ds else None}")
        if (acc, fr) not in cache: cache[(acc, fr)] = P7.model_features(AF.read_model(ctx.fh, ctx.idx, acc, fr, "cif"), U)
        m = cache[(acc, fr)]; i = q - m["begin"]
        if m["aa"][i] != "N" or r["rsa"] == "NA" or abs(m["asa"][i] / P7.TIEN_MAX["N"] - float(r["rsa"])) > 0.0011: probs.append(f"rsa table {r['rsa']} vs {m['asa'][i] / P7.TIEN_MAX['N']:.3f}")
        outcome[sid] = (chk, probs)
        if n % 25 == 0 or n == len(union): log(f"  recomputed {n} of {len(union)} sites, {time.time()-t0:.0f} s")
    ctx.close()
    for name, smp in (("run 1 (seed %d)" % SEED_A, s1_), ("run 2 (seed %d)" % SEED_A, s2_), ("run 3 (seed %d)" % SEED_B, s3_)):
        nchk = sum(1 for s in smp if outcome[s][0]); bad_s = [(s, outcome[s][1]) for s in smp if outcome[s][1]]
        add(f"independent recomputation {name}", not bad_s and nchk / len(smp) >= GATE_CHECKABLE,
            f"{len(smp)} sites, checkable by the position method {nchk} ({100*nchk/len(smp):.1f}%), disagreements {len(bad_s)} {bad_s[:3]}")
    allok = all(ok for _, ok in res)
    with open(VERDICT, "w") as o:
        o.write(("PASSED" if allok else "FAILED") + f"\n{time.strftime('%Y-%m-%d %H:%M:%S')}\ntable md5 {md}\n")
        for n_, ok in res: o.write(f"{n_}\t{'PASSED' if ok else 'FAILED'}\n")
    log("SECTION 3 VERDICT: " + ("PASSED" if allok else "FAILED") + f"  (written to {VERDICT})")
    log(f"section 3 time {time.time()-t0:.1f} s")
    return allok

SECTIONS = {"1": (1, "inputs_timing", s1), "2": (2, "features_table", s2), "3": (3, "checks", s3)}
if __name__ == "__main__":
    arg = sys.argv[1] if len(sys.argv) > 1 else "all"
    for a in (["1", "2", "3"] if arg == "all" else [arg]):
        k, name, fn = SECTIONS[a]
        if not run(k, name, fn):
            print(f"Section {k} did not pass. Stopping."); sys.exit(1)
    print("Finished.")
# ---- END OF FILE ----
