# SglyLUAD_21_extract.py  (SglyLUAD, script 21)
# Written 2026-10-29. Called by SglyLUAD_21_celltype_enzymes.R (R finds a Python with h5py, numpy and pandas and runs this file).
# Reads the HLCA full h5ad (CELLxGENE, Sikkema et al. 2023) in ONE streaming pass over the raw counts (raw/X, CSR) and keeps only
#   (a) the cells of lung adenocarcinoma (disease == "lung adenocarcinoma") and of tumour-adjacent normal lung (lung_condition == "Healthy (tumor adjacent)"),
#   (b) the columns of the genes named on the command line (exactly one column per gene symbol in var/feature_name, otherwise it stops).
# It writes: 21_cells.tsv (one row per kept cell, labels and the raw total counts computed from raw/X), 21_counts_long.tsv.gz (row, gene, count; non-zero entries only),
#            21_genes.tsv (gene, Ensembl id, column), 21_extract_ok.txt (md5 of the three files, timings, versions).
# No random numbers. No expression value is judged here. Usage:
#   python SglyLUAD_21_extract.py --check
#   python SglyLUAD_21_extract.py <h5ad> <outdir> <comma separated genes> <logfile>
import sys, os, time, hashlib

def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()

def main():
    if len(sys.argv) == 2 and sys.argv[1] == "--check":
        import h5py, numpy, pandas
        print("CHECK_OK h5py %s numpy %s pandas %s python %s" % (h5py.__version__, numpy.__version__, pandas.__version__, sys.version.split()[0]))
        return
    if len(sys.argv) != 5:
        raise SystemExit("usage: python SglyLUAD_21_extract.py <h5ad> <outdir> <genes,comma separated> <logfile>")
    h5path, outdir, genes_csv, logfile = sys.argv[1:5]
    genes = [g for g in genes_csv.split(",") if g]
    if len(set(genes)) != len(genes):
        raise SystemExit("Gene list has duplicates")
    import h5py, numpy as np, pandas as pd
    lf = open(logfile, "a", encoding="utf-8")
    t0 = time.time()
    def log(msg):
        line = "[%7.1f s] %s" % (time.time() - t0, msg)
        print(line, flush=True); lf.write(line + "\n"); lf.flush()
    try:
        log("SglyLUAD_21_extract.py started; h5py %s numpy %s pandas %s python %s" % (h5py.__version__, np.__version__, pd.__version__, sys.version.split()[0]))
        log("file %s size %d bytes" % (h5path, os.path.getsize(h5path)))
        f = h5py.File(h5path, "r")
        o = f["obs"]
        def cat(g0, c):
            g = g0[c]; codes = g["codes"][:]; cats = g["categories"][:]
            cats = np.array([x.decode() if isinstance(x, bytes) else x for x in cats], dtype=object)
            out = np.where(codes < 0, "<NA>", cats[np.clip(codes, 0, None)])
            return out
        cols = ["disease", "lung_condition", "study", "donor_id", "sample", "original_ann_nonharmonized", "ann_level_1", "ann_level_2", "ann_level_3", "ann_finest_level"]
        D = pd.DataFrame({c: cat(o, c) for c in cols})
        D["obs_total_counts"] = o["total_counts"][:]
        ids = o["_index"][:]
        D["cell_id"] = [x.decode() if isinstance(x, bytes) else x for x in ids]
        N = len(D)
        log("obs read: %d cells" % N)
        is_luad = (D["disease"] == "lung adenocarcinoma").values
        is_adj = (D["lung_condition"] == "Healthy (tumor adjacent)").values
        log("lung adenocarcinoma cells %d; tumour-adjacent normal cells %d; both flags on one cell: %d" % (is_luad.sum(), is_adj.sum(), (is_luad & is_adj).sum()))
        if is_luad.sum() != 62807 or is_adj.sum() != 176937 or (is_luad & is_adj).any():
            raise RuntimeError("Cell counts differ from the structure check of 2026-10-29 (62807 and 176937, no overlap). Stopping.")
        sel = is_luad | is_adj
        # genes: exactly one column per symbol
        fn = cat(f["var"], "feature_name")
        vid = np.array([x.decode() if isinstance(x, bytes) else x for x in f["var"]["_index"][:]], dtype=object)
        rvid = np.array([x.decode() if isinstance(x, bytes) else x for x in f["raw/var"]["_index"][:]], dtype=object)
        if not np.array_equal(vid, rvid):
            raise RuntimeError("var and raw/var index differ. Stopping.")
        gcol = []
        for g in genes:
            w = np.flatnonzero(fn == g)
            if len(w) != 1:
                raise RuntimeError("Gene %s has %d columns in var/feature_name (need exactly 1). Stopping." % (g, len(w)))
            gcol.append(int(w[0]))
        nvar = len(fn)
        lut = np.full(nvar, -1, dtype=np.int16)
        for j, c in enumerate(gcol):
            lut[c] = j
        pd.DataFrame({"gene": genes, "ensembl": [vid[c] for c in gcol], "column": gcol}).to_csv(os.path.join(outdir, "21_genes.tsv"), sep="\t", index=False)
        log("genes: %d, all found once" % len(genes))
        X = f["raw/X"]
        shp = X.attrs["shape"]
        if int(shp[0]) != N or int(shp[1]) != nvar:
            raise RuntimeError("raw/X shape differs from obs/var. Stopping.")
        indptr = X["indptr"][:]
        dset = X["data"]; iset = X["indices"]
        if int(indptr[-1]) != dset.shape[0] or iset.shape[0] != dset.shape[0]:
            raise RuntimeError("indptr and data lengths differ. Stopping.")
        log("raw/X: %d cells x %d genes, %d stored entries; streaming in blocks of about 60 million entries" % (N, nvar, dset.shape[0]))
        target = 60000000
        raw_tot = np.zeros(N, dtype=np.float64)
        R, Gi, V = [], [], []
        i0 = 0; blk = 0; done_nnz = 0; total_nnz = int(indptr[-1])
        while i0 < N:
            i1 = int(np.searchsorted(indptr, indptr[i0] + target, side="right")) - 1
            if i1 <= i0: i1 = i0 + 1
            if i1 > N: i1 = N
            a = int(indptr[i0]); b = int(indptr[i1])
            data = dset[a:b]; ind = iset[a:b]
            ip = indptr[i0:i1 + 1]
            lens = np.diff(ip); starts = ip[:-1] - a
            nz = lens > 0
            if data.size:
                rs = np.zeros(i1 - i0, dtype=np.float64)
                rs[nz] = np.add.reduceat(data, starts[nz], dtype=np.float64)
                raw_tot[i0:i1] = rs
            lv = lut[ind]
            pos = np.flatnonzero(lv >= 0)
            if pos.size:
                rows = np.searchsorted(ip, a + pos, side="right") - 1 + i0
                keep = sel[rows]
                R.append(rows[keep].astype(np.int64)); Gi.append(lv[pos][keep].astype(np.int16)); V.append(data[pos][keep].astype(np.float64))
            blk += 1; done_nnz += (b - a)
            el = time.time() - t0
            frac = done_nnz / total_nnz
            log("block %d rows %d-%d done; %.1f%% of entries; elapsed %.1f min; estimated total %.1f min (a guess from the speed so far)" % (blk, i0, i1, 100 * frac, el / 60, el / 60 / max(frac, 1e-9)))
            i0 = i1
        R = np.concatenate(R) if R else np.zeros(0, dtype=np.int64)
        Gi = np.concatenate(Gi) if Gi else np.zeros(0, dtype=np.int16)
        V = np.concatenate(V) if V else np.zeros(0)
        if V.size and not np.all(V == np.round(V)):
            raise RuntimeError("Non-integer values in raw/X for the kept genes. Stopping.")
        log("kept entries: %d (cells x genes non-zero)" % V.size)
        sel_idx = np.flatnonzero(sel)
        C = D.iloc[sel_idx].copy()
        C.insert(0, "row", sel_idx)
        C["raw_total"] = raw_tot[sel_idx]
        d = np.abs(C["raw_total"].values - C["obs_total_counts"].values)
        rel = d / np.maximum(C["obs_total_counts"].values, 1.0)
        log("raw_total (sum of raw/X row) against obs total_counts for the kept cells: share equal within 1e-6 relative = %.4f; largest relative difference %.3g; cells with raw_total 0: %d" % ((rel < 1e-6).mean(), rel.max(), int((C["raw_total"].values == 0).sum())))
        C = C.rename(columns={"original_ann_nonharmonized": "author_label"})
        C = C[["row", "cell_id", "donor_id", "sample", "study", "disease", "lung_condition", "author_label", "ann_level_1", "ann_level_2", "ann_level_3", "ann_finest_level", "raw_total", "obs_total_counts"]]
        pc = os.path.join(outdir, "21_cells.tsv"); pl = os.path.join(outdir, "21_counts_long.tsv.gz")
        C.to_csv(pc, sep="\t", index=False)
        L = pd.DataFrame({"row": R, "gene": np.array(genes, dtype=object)[Gi], "count": V.astype(np.int64)})
        L.to_csv(pl, sep="\t", index=False, compression="gzip")
        pg = os.path.join(outdir, "21_genes.tsv")
        info = ["date %s" % time.strftime("%Y-%m-%d %H:%M:%S"), "h5ad size %d" % os.path.getsize(h5path), "cells kept %d" % len(C), "entries kept %d" % V.size,
                "minutes %.1f" % ((time.time() - t0) / 60), "h5py %s numpy %s pandas %s" % (h5py.__version__, np.__version__, pd.__version__),
                "21_cells.tsv %s" % md5(pc), "21_counts_long.tsv.gz %s" % md5(pl), "21_genes.tsv %s" % md5(pg)]
        with open(os.path.join(outdir, "21_extract_ok.txt"), "w") as fo:
            fo.write("\n".join(info) + "\n")
        log("written: %s, %s, %s" % (pc, pl, pg))
        log("DONE in %.1f min" % ((time.time() - t0) / 60))
    except Exception as e:
        log("STOPPED: %s: %s" % (type(e).__name__, e))
        raise
    finally:
        lf.close()

main()
