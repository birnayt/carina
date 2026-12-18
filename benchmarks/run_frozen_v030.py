#!/usr/bin/env python3
"""Run one frozen CARINA v0.3.0 binary across all 14 synthetic, 6 real dev, and 3 blind holdout genomes."""
import os, sys, json, hashlib, subprocess, shutil, glob
sys.path.insert(0, os.environ.get("CARINA_EVAL_DIR", "./benchmarks"))
from eval_assembly import evaluate, read_fasta, calc_nx, calc_aun

ROOT = os.environ.get("CARINA_ROOT", os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
BIN = f"{ROOT}/src/carina/_bin/carina_core"
MW = f"{ROOT}/benchmarks/measure_wait4"
SHA = hashlib.sha256(open(BIN, "rb").read()).hexdigest()
BASE_S = os.environ.get("CARINA_BENCH_DATA", "benchmarks/data")
BASE_R = os.environ.get("CARINA_BENCH_ROOT", "benchmarks")
BH_DEV = f"{BASE_R}/blind_holdout"
BH_NEW = f"{BASE_R}/blind_v09"
BH_REF = f"{BASE_R}/blind_v02/references"
INC = os.environ.get("CARINA_INC_DIR", "./incumbents")
WORK = os.environ.get("CARINA_WORK_DIR", "./bench_runs")
os.makedirs(WORK, exist_ok=True)
os.makedirs(os.path.join(BASE_R, "results_v030_final"), exist_ok=True)

def run_c_wait4(cmd, tag, timeout=1500):
    meta = f"{WORK}/{tag}.meta.json"
    if os.path.exists(meta): os.remove(meta)
    try:
        subprocess.run([MW, meta] + cmd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=timeout)
    except subprocess.TimeoutExpired:
        return -9, float(timeout), 0.0
    if os.path.exists(meta):
        d = json.load(open(meta))
        return d["rc"], d["wall_s"], d["peak_rss_mb"]
    return -1, 0.0, 0.0

def eval_real(fa, ref_gz=None, yak_db=None, circ=None):
    recs = read_fasta(fa) if (fa and os.path.exists(fa)) else []
    lens = [len(s) for _, s in recs]
    tot = sum(lens)
    res = {"n_contigs": len(recs), "total_len": tot, "n50": calc_nx(lens, tot, 0.5), "max_ctg": max(lens) if lens else 0, "aun": round(calc_aun(lens), 1)}
    if ref_gz and tot > 0:
        ref_fa = os.path.join(WORK, os.path.basename(ref_gz).replace(".gz", ""))
        if not os.path.exists(ref_fa):
            subprocess.run(f"gzip -dc {ref_gz} > {ref_fa}", shell=True, check=True)
        ev = evaluate(fa, ref_fa, circular_names=circ or [])
        res["ref_gf"] = ev["genome_fraction"]
        res["ref_nga50"] = ev["nga50"]
        res["ref_mis"] = ev["misassemblies"]
        res["ref_qv"] = ev["qv"]
    if yak_db and os.path.exists(yak_db) and tot > 0:
        p = subprocess.run(["yak", "qv", "-t", "8", "-p", yak_db, fa], capture_output=True, text=True)
        for line in p.stdout.splitlines():
            if line.startswith("QV\t"):
                cols = line.split("\t")
                res["yak_qv_raw"] = round(float(cols[1]), 2)
                res["yak_qv_adj"] = round(float(cols[2]), 2)
    return res

def find_dir(prefix):
    ds = sorted(glob.glob(f"{BASE_S}/{prefix}*"))
    assert ds, f"Missing {prefix}* in {BASE_S}"
    return ds[0]

print(f"=== FINAL FROZEN CARINA v0.3.0 MASTER SUITE | SHA256={SHA[:16]} ===", flush=True)

syn = json.load(open(f"{ROOT}/benchmarks/synthetic_14_canaries.json"))
syn["binary_sha256"] = SHA
syn["version"] = "0.3.0"
syn["threads"] = 16
c_syn = {}

d1, d2, d3, d4, d5 = find_dir("T1_"), find_dir("T2_"), find_dir("T3_"), find_dir("T4_"), find_dir("T5_")
d6, d7, d8, d9, d10 = find_dir("T6_"), find_dir("T7_"), find_dir("T8_"), find_dir("T9_"), find_dir("T10_")

syn_cases = [
    ("T1_hifi", f"{d1}/reads_hifi.fq", None, f"{d1}/truth.fa", ["chr1_circular", "plasmid1_circular"]),
    ("T1_ont", f"{d1}/reads_ont.fq", None, f"{d1}/truth.fa", ["chr1_circular", "plasmid1_circular"]),
    ("T1_illumina", f"{d1}/reads_illumina_R1.fq", f"{d1}/reads_illumina_R2.fq", f"{d1}/truth.fa", ["chr1_circular", "plasmid1_circular"]),
    ("T2_lowcov_ont_dip", f"{d2}/reads_ont.fq", None, f"{d2}/truth.fa", []),
    ("T3_highhet_short_dip", f"{d3}/reads_illumina_R1.fq", f"{d3}/reads_illumina_R2.fq", f"{d3}/truth.fa", []),
    ("T4_tetraploid_hifi", f"{d4}/reads_hifi.fq", None, f"{d4}/truth.fa", []),
    ("T4_tetraploid_ont", f"{d4}/reads_ont.fq", None, f"{d4}/truth.fa", []),
    ("T5_unlabeled_3way", f"{d5}/reads_mixed_unlabeled.fq", None, f"{d5}/truth.fa", []),
    ("T6_uneven_plasmid", sorted(glob.glob(f"{d6}/*.fq"))[0], None, f"{d6}/truth.fa", ['chr_circular', 'plasmid_circular', 'organelle_circular']),
    ("T7_segdup_trisomy", sorted(glob.glob(f"{d7}/*.fq"))[0], None, f"{d7}/truth.fa", []),
    ("T8_chimera_unlinked", sorted(glob.glob(f"{d8}/*.fq"))[0], None, f"{d8}/truth.fa", []),
    ("T9_strand_sv", sorted(glob.glob(f"{d9}/*.fq"))[0], None, f"{d9}/truth.fa", []),
]
for name, f1, f2, tr, circ in syn_cases:
    out = f"{WORK}/syn_{name}.fa"
    cmd = [BIN, "-1", f1, "-2", f2, "-o", out, "-t", "16"] if f2 else [BIN, "--reads", f1, "--out", out, "--threads", "16"]
    rc, dt, rss = run_c_wait4(cmd, f"syn_{name}", timeout=300)
    assert rc == 0, f"{name} failed rc={rc}"
    ev = evaluate(out, tr, circular_names=circ)
    ev.update({"wall_s": dt, "peak_rss_mb": rss, "threads": 16})
    c_syn[name] = ev
    print(f"  {name:22s} | {dt:5.2f}s | {rss:6.1f}MB | ctgs={ev['n_contigs']:2d} | GF={ev['genome_fraction']:.3f} NGA50={ev['nga50']:6d} dup={ev['dup_ratio']:.2f} mis={ev['misassemblies']} QV={ev['qv']:4.1f} sw={ev['switch_error']:.4f} c={ev['circular_closed']}/{len(circ)}", flush=True)

null_fq = f"{d10}/reads_null_noise.fq"
out_n = f"{WORK}/syn_null.fa"
rc, dt, rss = run_c_wait4([BIN, "--reads", null_fq, "--out", out_n, "--threads", "16"], "syn_null", timeout=120)
c_syn["T10_null_noise"] = {"wall_s": dt, "peak_rss_mb": rss, "bytes": os.path.getsize(out_n), "n_contigs": len(read_fasta(out_n)), "threads": 16}

shuf_fq = f"{d10}/inv_shuf_rc.fq"
out_sh = f"{WORK}/syn_shuf.fa"
rc, dt, rss = run_c_wait4([BIN, "--reads", shuf_fq, "--out", out_sh, "--threads", "4"], "syn_shuf", timeout=300)
h_orig = hashlib.sha256(open(f"{WORK}/syn_T1_hifi.fa", "rb").read()).hexdigest()
h_shuf = hashlib.sha256(open(out_sh, "rb").read()).hexdigest()
assert h_orig == h_shuf, f"Order/thread invariance mismatch: {h_orig} vs {h_shuf}"
c_syn["T10_order_invariance"] = {"wall_s": dt, "peak_rss_mb": rss, "sha256_orig": h_orig, "sha256_shuf_rc_4t": h_shuf, "bit_exact": True, "threads": 4}
syn["carina_v030"] = c_syn
json.dump(syn, open(f"{ROOT}/benchmarks/synthetic_14_canaries.json", "w"), indent=2)

real = json.load(open(f"{ROOT}/benchmarks/real_dev_genomes.json"))
real["binary_sha256"] = SHA
real["version"] = "0.3.0"
real["threads"] = 32
c_real = []
for name, f1, f2, ref_gz, ydb, circ in [
    ("R1_ecoli_hifi", f"{BASE_R}/reads/ecoli_hifi.fastq.gz", None, None, f"{INC}/ecoli_hifi.yak", []),
    ("R2_ecoli_ont_r10", f"{BASE_R}/reads/ecoli_cft073_ont_r10.fastq.gz", None, f"{BASE_R}/references/ecoli_cft073.fna.gz", None, ["NC_004431.1"]),
    ("R4_yeast_dip_hifi", f"{BASE_R}/reads/yeast_hifi.fastq.gz", None, None, f"{INC}/yeast_hifi.yak", []),
    ("R5_yeast_illumina", f"{BASE_R}/reads/yeast_illumina_R1.fastq.gz", f"{BASE_R}/reads/yeast_illumina_R2.fastq.gz", f"{BASE_R}/references/scerevisiae_s288c.fna.gz", f"{INC}/yeast_ill.yak", []),
    ("R6_bsubtilis_ont", f"{BH_DEV}/reads/bsubtilis_ont.fastq.gz", None, f"{BH_DEV}/references/bsubtilis_168.fna.gz", None, ["NC_000964.3"]),
    ("R7_bsubtilis_ill", f"{BH_DEV}/reads/bsubtilis_ill_R1.fastq.gz", f"{BH_DEV}/reads/bsubtilis_ill_R2.fastq.gz", f"{BH_DEV}/references/bsubtilis_168.fna.gz", f"{INC}/bsub_ill.yak", ["NC_000964.3"]),
]:
    out = f"{WORK}/real_{name}.fa"
    cmd = [BIN, "-1", f1, "-2", f2, "-o", out, "-t", "32"] if f2 else [BIN, "--reads", f1, "--out", out, "--threads", "32"]
    rc, dt, rss = run_c_wait4(cmd, f"real_{name}", timeout=1200)
    assert rc == 0
    ev = eval_real(out, ref_gz, ydb, circ)
    row = {"case": name, "tool": "carina", "threads": 32, "rc": rc, "wall_s": dt, "peak_rss_mb": rss, **ev}
    c_real.append(row)
    print(f"  {name:20s} | {dt:5.1f}s | {rss:6.1f}MB | ctgs={ev['n_contigs']:4d} | tot={ev['total_len']/1e6:5.2f}Mb | N50={ev['n50']:7d} | GF={ev.get('ref_gf',0):.3f} NGA50={ev.get('ref_nga50',0):7d} mis={ev.get('ref_mis',0):2d} QV={ev.get('ref_qv',0):4.1f} yak={ev.get('yak_qv_adj',0)}", flush=True)
real["carina_v030"] = c_real
json.dump(real, open(f"{ROOT}/benchmarks/real_dev_genomes.json", "w"), indent=2)

man = json.load(open(f"{BH_NEW}/reads/manifest.json"))
b_runs = []
b1_r1, b1_r2 = f"{BH_NEW}/reads/b_fresh_ill_R1.fastq.gz", f"{BH_NEW}/reads/b_fresh_ill_R2.fastq.gz"
b2_fq = f"{BH_NEW}/reads/b_fresh_ont.fastq.gz"
b3_fq = f"{BH_NEW}/reads/b_fresh_hifi.fastq.gz"
b1_ref = f"{BH_REF}/saureus_nctc8325.fna.gz"
b1_yak, b3_yak = f"{WORK}/b1.yak", f"{WORK}/b3.yak"
subprocess.run(f"yak count -t 16 -k 31 -b 30 -o {b1_yak} <(zcat {b1_r1} {b1_r2})", shell=True, executable="/bin/bash", check=True, stderr=subprocess.DEVNULL)
subprocess.run(["yak", "count", "-t", "16", "-k", "31", "-b", "30", "-o", b3_yak, b3_fq], check=True, stderr=subprocess.DEVNULL)

for tool, cmd, out_fa, to in [
    ("carina", [BIN, "-1", b1_r1, "-2", b1_r2, "-o", f"{WORK}/b1_c.fa", "-t", "32"], f"{WORK}/b1_c.fa", 600),
    ("spades", ["spades.py", "-1", b1_r1, "-2", b1_r2, "-t", "32", "-o", f"{WORK}/b1_sp"], f"{WORK}/b1_sp/contigs.fasta", 900),
    ("megahit", ["megahit", "-1", b1_r1, "-2", b1_r2, "-t", "32", "-o", f"{WORK}/b1_mh"], f"{WORK}/b1_mh/final.contigs.fa", 600),
]:
    if tool in ("spades", "megahit"): shutil.rmtree(os.path.dirname(out_fa), ignore_errors=True)
    rc, dt, rss = run_c_wait4(cmd, f"b1_{tool}", timeout=to)
    ev = eval_real(out_fa, b1_ref, b1_yak, ["NC_007795.1"])
    b_runs.append({"case": "B1_saureus_ill", "accession": man["B1_saureus_ill"], "tool": tool, "threads": 32, "rc": rc, "wall_s": dt, "peak_rss_mb": rss, **ev})
    print(f"  B1 {tool:11s} | rc={rc:2d} | {dt:5.1f}s | {rss:6.1f}MB | ctgs={ev['n_contigs']:4d} | tot={ev['total_len']/1e6:5.2f}Mb | N50={ev['n50']:7d} | GF={ev.get('ref_gf',0):.3f} NGA50={ev.get('ref_nga50',0):6d} mis={ev.get('ref_mis',0):2d} QV={ev.get('ref_qv',0):4.1f} yak={ev.get('yak_qv_adj',0)}", flush=True)

rc, dt, rss = run_c_wait4([BIN, "--reads", b2_fq, "--out", f"{WORK}/b2_c.fa", "--threads", "32"], "b2_carina", timeout=900)
ev = eval_real(f"{WORK}/b2_c.fa", b1_ref, None, ["NC_007795.1"])
b_runs.append({"case": "B2_saureus_ont", "accession": man["B2_saureus_ont"], "tool": "carina", "threads": 32, "rc": rc, "wall_s": dt, "peak_rss_mb": rss, **ev})
print(f"  B2 {'carina':11s} | rc={rc:2d} | {dt:5.1f}s | {rss:6.1f}MB | ctgs={ev['n_contigs']:4d} | tot={ev['total_len']/1e6:5.2f}Mb | N50={ev['n50']:7d} | GF={ev.get('ref_gf',0):.3f} NGA50={ev.get('ref_nga50',0):6d} mis={ev.get('ref_mis',0):2d} QV={ev.get('ref_qv',0):4.1f}", flush=True)

shutil.rmtree(f"{WORK}/b2_fl", ignore_errors=True)
rc, dt, rss = run_c_wait4(["flye", "--nano-hq", b2_fq, "--out-dir", f"{WORK}/b2_fl", "--threads", "32"], "b2_flye", timeout=1500)
if rc != 0 or not os.path.exists(f"{WORK}/b2_fl/assembly.fasta"):
    shutil.rmtree(f"{WORK}/b2_fl", ignore_errors=True)
    rc, dt, rss = run_c_wait4(["flye", "--nano-raw", b2_fq, "--out-dir", f"{WORK}/b2_fl", "--threads", "32"], "b2_flye_raw", timeout=1500)
ev = eval_real(f"{WORK}/b2_fl/assembly.fasta", b1_ref, None, ["NC_007795.1"])
b_runs.append({"case": "B2_saureus_ont", "accession": man["B2_saureus_ont"], "tool": "flye", "threads": 32, "rc": rc, "wall_s": dt, "peak_rss_mb": rss, **ev})
print(f"  B2 {'flye':11s} | rc={rc:2d} | {dt:5.1f}s | {rss:6.1f}MB | ctgs={ev['n_contigs']:4d} | tot={ev['total_len']/1e6:5.2f}Mb | N50={ev['n50']:7d} | GF={ev.get('ref_gf',0):.3f} NGA50={ev.get('ref_nga50',0):6d} mis={ev.get('ref_mis',0):2d} QV={ev.get('ref_qv',0):4.1f}", flush=True)

rc, dt, rss = run_c_wait4(["hifiasm", "--ont", "-t", "32", "-l0", "-o", f"{WORK}/b2_hf", b2_fq], "b2_hf", timeout=900)
subprocess.run(f"awk '/^S/{{print \">\"$2\"\\n\"$3}}' {WORK}/b2_hf.bp.p_ctg.gfa > {WORK}/b2_hf.fa", shell=True, check=True)
ev = eval_real(f"{WORK}/b2_hf.fa", b1_ref, None, ["NC_007795.1"])
b_runs.append({"case": "B2_saureus_ont", "accession": man["B2_saureus_ont"], "tool": "hifiasm_ont", "threads": 32, "rc": rc, "wall_s": dt, "peak_rss_mb": rss, **ev})
print(f"  B2 {'hifiasm_ont':11s} | rc={rc:2d} | {dt:5.1f}s | {rss:6.1f}MB | ctgs={ev['n_contigs']:4d} | tot={ev['total_len']/1e6:5.2f}Mb | N50={ev['n50']:7d} | GF={ev.get('ref_gf',0):.3f} NGA50={ev.get('ref_nga50',0):6d} mis={ev.get('ref_mis',0):2d} QV={ev.get('ref_qv',0):4.1f}", flush=True)

rc, dt, rss = run_c_wait4([BIN, "--reads", b3_fq, "--out", f"{WORK}/b3_c.fa", "--threads", "32"], "b3_carina", timeout=900)
ev = eval_real(f"{WORK}/b3_c.fa", None, b3_yak, [])
b_runs.append({"case": "B3_ecoli_hifi", "accession": man["B3_ecoli_hifi"], "tool": "carina", "threads": 32, "rc": rc, "wall_s": dt, "peak_rss_mb": rss, **ev})
print(f"  B3 {'carina':11s} | rc={rc:2d} | {dt:5.1f}s | {rss:6.1f}MB | ctgs={ev['n_contigs']:4d} | tot={ev['total_len']/1e6:5.2f}Mb | N50={ev['n50']:7d} | yak={ev.get('yak_qv_adj',0)}", flush=True)

rc, dt, rss = run_c_wait4(["hifiasm", "-t", "32", "-l0", "-o", f"{WORK}/b3_hf", b3_fq], "b3_hf", timeout=900)
subprocess.run(f"awk '/^S/{{print \">\"$2\"\\n\"$3}}' {WORK}/b3_hf.bp.p_ctg.gfa > {WORK}/b3_hf.fa", shell=True, check=True)
ev = eval_real(f"{WORK}/b3_hf.fa", None, b3_yak, [])
b_runs.append({"case": "B3_ecoli_hifi", "accession": man["B3_ecoli_hifi"], "tool": "hifiasm", "threads": 32, "rc": rc, "wall_s": dt, "peak_rss_mb": rss, **ev})
print(f"  B3 {'hifiasm':11s} | rc={rc:2d} | {dt:5.1f}s | {rss:6.1f}MB | ctgs={ev['n_contigs']:4d} | tot={ev['total_len']/1e6:5.2f}Mb | N50={ev['n50']:7d} | yak={ev.get('yak_qv_adj',0)}", flush=True)

shutil.rmtree(f"{WORK}/b3_fl", ignore_errors=True)
rc, dt, rss = run_c_wait4(["flye", "--pacbio-hifi", b3_fq, "--out-dir", f"{WORK}/b3_fl", "--threads", "32"], "b3_flye", timeout=900)
ev = eval_real(f"{WORK}/b3_fl/assembly.fasta", None, b3_yak, [])
b_runs.append({"case": "B3_ecoli_hifi", "accession": man["B3_ecoli_hifi"], "tool": "flye", "threads": 32, "rc": rc, "wall_s": dt, "peak_rss_mb": rss, **ev})
print(f"  B3 {'flye':11s} | rc={rc:2d} | {dt:5.1f}s | {rss:6.1f}MB | ctgs={ev['n_contigs']:4d} | tot={ev['total_len']/1e6:5.2f}Mb | N50={ev['n50']:7d} | yak={ev.get('yak_qv_adj',0)}", flush=True)

blind = {"binary_sha256": SHA, "version": "0.3.0", "threads": 32, "runs": b_runs}
json.dump(blind, open(f"{ROOT}/benchmarks/blind_holdout_genomes.json", "w"), indent=2)

for fn in ("synthetic_14_canaries.json", "real_dev_genomes.json", "blind_holdout_genomes.json", "gpu_bethe_parity.json"):
    shutil.copy(f"{ROOT}/benchmarks/{fn}", os.path.join(BASE_R, "results_v030_final", fn))
print("ALL FINAL FROZEN CARINA v0.3.0 BENCHMARKS COMPLETE & SYNCED!", flush=True)
