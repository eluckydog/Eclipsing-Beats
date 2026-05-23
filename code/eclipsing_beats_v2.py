# -*- coding: utf-8 -*-
"""Eclipsing Beats v2 — 食双星相位折叠分析"""

from __future__ import annotations
import sys, os, json, argparse, csv
from typing import Optional, Any
import numpy as np
from numpy import ndarray
from scipy import stats, signal, optimize
from scipy.stats import vonmises
from datetime import datetime, timezone


# ── 工具 ──────────────────────────────────────────────

def extract_tess_lc(fpath: str) -> tuple[Optional[ndarray], Optional[ndarray], Optional[ndarray]]:
    from astropy.io import fits
    hdul = fits.open(fpath)
    tp = hdul[1].data
    median_img = np.median(tp["FLUX"], axis=0)
    yp, xp = np.unravel_index(np.argmax(median_img), median_img.shape)
    
    h, w = median_img.shape
    src_region = [(yp+dy, xp+dx) for dy in range(-1,2) for dx in range(-1,2)
                  if 0 <= yp+dy < h and 0 <= xp+dx < w]
    sky_region = []
    for dy in range(-8, 9):
        for dx in range(-8, 9):
            r = np.sqrt(dy**2 + dx**2)
            if 5 <= r <= 8 and (abs(dy) > 2 or abs(dx) > 2):
                sy, sx = yp+dy, xp+dx
                if 0 <= sy < h and 0 <= sx < w:
                    sky_region.append((sy, sx))
    
    n = len(tp)
    src = np.array([np.mean([tp["FLUX"][i][y,x] for y,x in src_region]) for i in range(n)])
    sky = np.array([np.mean([tp["FLUX"][i][y,x] for y,x in sky_region]) for i in range(n)])
    net = src - sky
    time, qual = tp["TIME"], tp["QUALITY"]
    good = (qual < 256) & np.isfinite(net) & (net > 5)
    if np.sum(good) < 10:
        good = np.isfinite(net) & (net > 5)
    t, f = time[good], net[good]
    
    if len(t) < 10:
        hdul.close()
        return None, None, None
    
    for _ in range(3):
        zs = np.abs(stats.zscore(f))
        if np.max(zs) < 3 or len(f) < 10:
            break
        t, f = t[zs < 3], f[zs < 3]
    
    mag = -2.5 * np.log10(f / np.median(f))
    hdul.close()
    return t, mag, f


def download_tess(ra: float, dec: float, name: str, sector: int, outdir: str) -> tuple[Optional[str], str]:
    import urllib.request
    clean = name.replace(" ", "_").replace("+", "p").replace("-", "m")
    fpath = os.path.join(outdir, f"{clean}_s{sector:04d}.fits")
    if os.path.exists(fpath) and os.path.getsize(fpath) > 1e6:
        return fpath, "cached"
    url = f"https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra={ra}&dec={dec}&x=30&y=30&sector={sector}"
    try:
        with urllib.request.urlopen(url, timeout=300) as resp:
            with open(fpath, "wb") as f:
                f.write(resp.read())
        return fpath, "ok"
    except Exception as e:
        return None, str(e)[:60]


def query_tess_sectors(ra: float, dec: float) -> list[int]:
    import urllib.request, json
    url = f"https://mast.stsci.edu/tesscut/api/v0.1/sector?ra={ra}&dec={dec}"
    try:
        with urllib.request.urlopen(url, timeout=10) as resp:
            data = json.loads(resp.read().decode())
            return sorted(set(int(s['sector']) for s in data['results']))
    except Exception as e:
        return []


# ── 核心分析 ──────────────────────────────────────────

def rayleigh_test(phase: ndarray) -> tuple[float, float]:
    n = len(phase)
    if n < 3:
        return 0.0, 1.0
    C = np.sum(np.cos(phase))
    S = np.sum(np.sin(phase))
    R = np.sqrt(C**2 + S**2) / n
    Z = 2 * n * R**2
    p = np.exp(-Z)
    return Z, p


def phase_fold(t: ndarray, period: float, epoch: float = 0) -> ndarray:
    return 2 * np.pi * np.mod((t - epoch) / period, 1.0)


def find_primary_minimum(t: ndarray, mag: ndarray, period: float, n_bins: int = 300) -> float:
    phase = phase_fold(t, period)
    bins = np.linspace(0, 2*np.pi, n_bins+1)
    bin_vals = np.zeros(n_bins)
    bin_cts = np.zeros(n_bins)
    for i in range(n_bins):
        mask = (phase >= bins[i]) & (phase < bins[i+1])
        if np.sum(mask) > 0:
            bin_vals[i] = np.median(mag[mask])
            bin_cts[i] = np.sum(mask)
    valid = bin_cts > 0
    if not np.any(valid):
        return 0.0
    min_idx = np.argmin(bin_vals)
    return (bins[min_idx] + bins[min_idx+1]) / 2


def analysis_binary(t: ndarray, mag: ndarray, period: float) -> dict[str, Any]:
    pri_phase = find_primary_minimum(t, mag, period)
    phase = phase_fold(t, period, epoch=pri_phase * period / (2*np.pi))
    
    Z, p_val = rayleigh_test(phase)
    n = len(t)
    baseline_h = float((t[-1] - t[0]) * 24)
    
    n_bins = 300
    bin_edges = np.linspace(0, 2*np.pi, n_bins+1)
    bin_mag = np.full(n_bins, np.nan)
    bin_err = np.full(n_bins, np.nan)
    for i in range(n_bins):
        mask = (phase >= bin_edges[i]) & (phase < bin_edges[i+1])
        if np.sum(mask) > 3:
            bin_mag[i] = np.median(mag[mask])
            bin_err[i] = np.std(mag[mask]) / np.sqrt(np.sum(mask))
    
    valid = np.isfinite(bin_mag)
    if np.sum(valid) < 10:
        return {"n_pts": n, "error": "too few valid bins"}
    
    median_level = np.median(bin_mag[valid])
    primary_depth = np.max(bin_mag[valid]) - np.min(bin_mag[valid])
    
    opp_phase = np.mod(pri_phase + np.pi, 2*np.pi)
    opp_mask = (phase >= opp_phase - np.pi/3) & (phase <= opp_phase + np.pi/3)
    if np.sum(opp_mask) > 3:
        secondary_depth = np.median(mag[opp_mask])
        secondary_baseline = np.median(mag[~(opp_mask | ((phase >= pri_phase - np.pi/3) & (phase <= pri_phase + np.pi/3)))])
        secondary_diff = secondary_baseline - secondary_depth
    else:
        secondary_depth = None
        secondary_diff = 0
    
    vm_result = fit_von_mises(phase, mag, pri_phase, opp_phase)
    etype, edesc = classify_eb(vm_result, primary_depth, secondary_diff)
    
    return {
        "n_pts": n,
        "baseline_h": baseline_h,
        "rayleigh_Z": float(Z),
        "rayleigh_p": float(p_val),
        "primary_phase": float(pri_phase),
        "primary_depth": float(primary_depth),
        "secondary_depth": float(secondary_diff),
        "mag_std": float(np.std(mag)),
        "von_mises": vm_result,
        "eb_type": etype,
        "eb_desc": edesc,
    }


def fit_von_mises(phase: ndarray, mag: ndarray, pri_phase: float, opp_phase: float) -> dict[str, Any]:
    mag_norm = mag - np.median(mag)
    
    def model(ph, mu1, k1, amp1, mu2, k2, amp2, c):
        v1 = vonmises.pdf(ph, k1, loc=mu1)
        v2 = vonmises.pdf(ph, k2, loc=mu2)
        return amp1 * v1 + amp2 * v2 + c
    
    p0 = [pri_phase, 15.0, -2.0, opp_phase, 10.0, -1.0, 0.0]
    ub = [2*np.pi, 100, 0, 2*np.pi, 100, 0, 1]
    lb = [0, 0.5, -10, 0, 0.5, -10, -1]
    
    try:
        popt, pcov = optimize.curve_fit(model, phase, mag_norm, p0=p0,
                                        bounds=(lb, ub), maxfev=5000)
        perr = np.sqrt(np.diag(pcov)) if pcov is not None else [0]*7
    except Exception:
        return {"error": "fit failed"}
    
    return {
        "mu1": float(popt[0] % (2*np.pi)),
        "kappa1": float(popt[1]),
        "amp1": float(popt[2]),
        "mu2": float(popt[3] % (2*np.pi)),
        "kappa2": float(popt[4]),
        "amp2": float(popt[5]),
        "baseline": float(popt[6]),
        "sep": min(abs(popt[0]-popt[3]) % (2*np.pi), abs(popt[3]-popt[0]) % (2*np.pi)),
        "k1_err": float(perr[1]),
        "k2_err": float(perr[4]),
    }


def classify_eb(vm: dict, depth: float, secondary_diff: float) -> tuple[str, str]:
    if "error" in vm:
        return "Unknown", "fit failed"
    k1, k2 = vm["kappa1"], vm["kappa2"]
    sep = vm["sep"] * 180 / np.pi
    depth_ratio = abs(secondary_diff / depth) if depth > 0 else 0
    
    if sep < 60:
        return "EW (W UMa)", "contact binary, shallow profile"
    elif k1 > 20 and k2 > 15 and depth_ratio < 0.4:
        return "EA (Algol)", "detached, narrow eclipses"
    elif k1 > 8 and k2 < 8:
        return "EB (beta Lyrae)", "semidetached, asymmetric"
    elif k1 > 10 and k2 > 10:
        return "EA (Algol)", "detached, narrow eclipses"
    elif k1 < 5 and k2 < 5 and sep > 100:
        return "EB (beta Lyrae)", "semidetached, broad profile"
    else:
        return "EB (beta Lyrae)", "semidetached, broad profile"


# ── O-C 多 sector 周期稳定性 ─────────────────────────

def epoch_drift_analysis(sectors_lc: list[tuple[ndarray, ndarray]], period: float, n_bins: int = 300) -> dict[str, Any]:
    """O-C 方法：追踪各 sector 的主力最小值偏移"""
    results = []
    
    for sidx, (t, mag) in enumerate(sectors_lc):
        if len(t) < 50:
            continue
        
        phase = 2 * np.pi * np.mod(t / period, 1.0)
        bins = np.linspace(0, 2*np.pi, n_bins+1)
        bin_vals = np.zeros(n_bins)
        bin_cts = np.zeros(n_bins)
        for i in range(n_bins):
            mask = (phase >= bins[i]) & (phase < bins[i+1])
            if np.sum(mask) > 0:
                bin_vals[i] = np.median(mag[mask])
                bin_cts[i] = np.sum(mask)
        
        valid = bin_cts > 0
        if not np.any(valid):
            continue
        
        min_idx = np.argmin(bin_vals)
        pri_phase = (bins[min_idx] + bins[min_idx+1]) / 2
        dt_obs = pri_phase / (2*np.pi) * period
        mid_time = np.mean(t)
        
        results.append({'sector': sidx, 'time': float(mid_time),
                        'dt_obs': float(dt_obs), 'phase': float(pri_phase)})
    
    if len(results) < 3:
        return {'error': f'need >=3 sectors, got {len(results)}'}
    
    times = np.array([e['time'] for e in results])
    dt_vals = np.array([e['dt_obs'] for e in results])
    
    # 对中点的 O-C 做线性拟合
    coeffs = np.polyfit(times - times[0], dt_vals, 1)
    drift_per_day = coeffs[0]
    drift_per_cycle = drift_per_day * period
    
    total_span = times[-1] - times[0]
    total_drift = drift_per_day * total_span
    
    # 残差标准偏差
    residuals = dt_vals - np.polyval(coeffs, times - times[0])
    rms = np.std(residuals)
    
    if abs(drift_per_cycle) < 0.5 / 86400:  # <0.5s/cycle
        verdict = "STABLE"
    elif abs(drift_per_cycle) < 5.0 / 86400:  # <5s/cycle
        verdict = "MARGINAL"
    else:
        verdict = "DRIFT DETECTED"
    
    return {
        'n_sectors': len(results),
        'timespan_d': float(total_span),
        'total_drift_d': float(total_drift),
        'drift_per_cycle_d': float(drift_per_cycle),
        'drift_per_cycle_s': float(drift_per_cycle * 86400),
        'drift_per_day_d': float(drift_per_day),
        'oc_rms_s': float(rms * 86400),
        'verdict': verdict,
        'sectors': results,
    }


# ── 扫描 ──────────────────────────────────────────────

def ls_periodogram(t: ndarray, mag: ndarray, p_min: float = 0.05, p_max: float = 50) -> dict[str, Any]:
    omegas = 2 * np.pi / np.linspace(p_min, p_max, 5000)
    ls = signal.lombscargle(t, mag, omegas, normalize=True)
    ls_peak_om = omegas[np.argmax(ls)]
    ls_period = 2 * np.pi / ls_peak_om
    
    rz = np.array([rayleigh_test(np.mod(t * om, 2*np.pi))[0] for om in omegas])
    rz_peak_om = omegas[np.argmax(rz)]
    rz_period = 2 * np.pi / rz_peak_om
    
    candidates = []
    sorted_idx = np.argsort(rz)[-5:]
    for idx in sorted_idx:
        p = 2 * np.pi / omegas[idx]
        candidates.append({"period": float(p), "rayleigh_z": float(rz[idx])})
    candidates.sort(key=lambda x: -x["rayleigh_z"])
    
    return {
        "ls_period": float(ls_period),
        "ls_power": float(np.max(ls)),
        "rz_period": float(rz_period),
        "rz_peak": float(np.max(rz)),
        "top_candidates": candidates,
    }


# ── CLI ──────────────────────────────────────────────

def _read_catalog(path: str) -> list[dict[str, str]]:
    with open(path, encoding='utf-8') as f:
        return list(csv.DictReader(f))


def cmd_list(args: argparse.Namespace) -> None:
    reader = _read_catalog(args.catalog)
    print(f"{'Name':<15} {'Type':<6} {'Period':>8} {'VMag':>5} {'Sectors':>6} Notes")
    print("-" * 75)
    for row in reader:
        nsect = len(row['tess_sectors'].split(','))
        print(f"{row['name']:<15} {row['type']:<6} {row['period_d']:>8} "
              f"{row['vmag']:>5} {nsect:>6} {row['notes']}")


def cmd_download(args: argparse.Namespace) -> None:
    reader = _read_catalog(args.catalog)
    targets = [r for r in reader if not args.name or args.name.lower() in r['name'].lower()]
    for tgt in targets:
        name = tgt['name']; ra = float(tgt['ra']); dec = float(tgt['dec'])
        sectors = [int(s.strip().lstrip('S')) for s in tgt['tess_sectors'].split(',')]
        print(f"\n{name} ({tgt['type']}, P={tgt['period_d']}d)")
        for s in sectors:
            fpath, status = download_tess(ra, dec, name, s, args.outdir)
            if fpath:
                sz = os.path.getsize(fpath) / 1e6
                if sz < 1.0:
                    os.remove(fpath)
                    print(f"  Sector {s:4d}: SKIP")
                else:
                    print(f"  Sector {s:4d}: {sz:6.1f} MB [{status}]")
            else:
                print(f"  Sector {s:4d}: FAIL [{status}]")


def cmd_analyze(args: argparse.Namespace) -> None:
    reader = _read_catalog(args.catalog)
    target = [r for r in reader if args.name.lower() in r['name'].lower()]
    if not target:
        print(f"Target '{args.name}' not found"); return
    tgt = target[0]
    name = tgt['name']; period = float(tgt['period_d'])
    sectors = [int(s.strip().lstrip('S')) for s in tgt['tess_sectors'].split(',')]
    
    print(f"Analyzing {name} (P={period}d, type={tgt['type']}, V={tgt['vmag']})")
    
    clean = name.replace(" ", "_").replace("+", "p").replace("-", "m")
    all_results = []; sector_lcs = []
    
    for s in sectors:
        fpath = os.path.join(args.outdir, f"{clean}_s{s:04d}.fits")
        if not os.path.exists(fpath) or os.path.getsize(fpath) < 1e6:
            continue
        t, mag, f = extract_tess_lc(fpath)
        if t is None or len(t) < 50:
            continue
        r = analysis_binary(t, mag, period)
        r['sector'] = s
        all_results.append(r)
        sector_lcs.append((t, mag))
        
        print(f"  S{s:4d}: {r['n_pts']:5d}pts, Z={r.get('rayleigh_Z',0):8.1f}, "
              f"depth={r.get('primary_depth',0):.4f}mag, {r.get('eb_type','?')}")
    
    if not all_results:
        print("  No valid data")
        return
    
    Zs = [r['rayleigh_Z'] for r in all_results]
    depths = [r['primary_depth'] for r in all_results]
    print(f"\n  -- Summary --")
    print(f"  Sectors: {len(all_results)}")
    print(f"  Rayleigh Z: mean={np.mean(Zs):.1f}, max={max(Zs):.1f}")
    print(f"  Primary depth: {np.mean(depths):.4f} +/- {np.std(depths):.4f} mag")
    print(f"  Binary type: {all_results[0]['eb_type']}")
    
    if len(sector_lcs) >= 3:
        print(f"\n  -- Eclipse Timing --")
        oc = epoch_drift_analysis(sector_lcs, period)
        if "error" not in oc:
            for s in oc["sectors"]:
                print(f"    S{s['sector']+1:2d}: t0={s['time']:.3f}, phase={s['phase']:.3f}")
        else:
            print(f"  Timing: {oc['error']}")


def cmd_catalog(args: argparse.Namespace) -> None:
    """List catalog targets by type, from candidates.csv (single source of truth)."""
    reader = _read_catalog(args.catalog)
    type_map = {"EA": "EA (Algol, detached)", "EB": "EB (beta Lyrae, semidetached)",
                "EW": "EW (W UMa, contact)"}
    cats = {}
    for row in reader:
        cat = type_map.get(row['type'], 'Other')
        entry = f"{row['name']} (V={row['vmag']}, P={row['period_d']}d)"
        cats.setdefault(cat, []).append(entry)
    print("TESS accessible eclipsing binaries by type:\n")
    for cat, stars in cats.items():
        print(f"  {cat}:")
        for s in stars:
            print(f"    - {s}")


def cmd_scan(args: argparse.Namespace) -> None:
    reader = _read_catalog(args.catalog)
    target = [r for r in reader if args.name.lower() in r['name'].lower()]
    if not target:
        print(f"Target '{args.name}' not found"); return
    tgt = target[0]; name = tgt['name']
    sectors = [int(s.strip().lstrip('S')) for s in tgt['tess_sectors'].split(',')]
    clean = name.replace(" ", "_").replace("+", "p").replace("-", "m")
    
    for s in sectors[:3]:
        fpath = os.path.join(args.outdir, f"{clean}_s{s:04d}.fits")
        if not os.path.exists(fpath) or os.path.getsize(fpath) < 1e6:
            continue
        t, mag, f = extract_tess_lc(fpath)
        if t is None or len(t) < 50:
            continue
        result = ls_periodogram(t, mag)
        print(f"\nSector {s}:")
        print(f"  LS: {result['ls_period']:.4f}d (pw={result['ls_power']:.2f})")
        print(f"  RZ: {result['rz_period']:.4f}d (Z={result['rz_peak']:.1f})")
        print(f"  True: {tgt['period_d']}d")
        for c in result['top_candidates'][:3]:
            r = c['period'] / float(tgt['period_d'])
            print(f"    P={c['period']:.4f}d Z={c['rayleigh_z']:.1f} ({r:.3f}x)")


def cmd_test(args: argparse.Namespace) -> None:
    """Run analysis on the bundled sample data."""
    root = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
    sample_dir = os.path.join(root, "sample")
    fpaths = sorted([os.path.join(sample_dir, f) for f in os.listdir(sample_dir) if f.endswith('.fits')])
    if not fpaths:
        print("No sample FITS files found in sample/")
        return
    for fpath in fpaths:
        name = os.path.basename(fpath).replace("_S", " S").replace(".fits", "")
        # Guess period from catalog
        period = 1.0
        with open(os.path.join(root, "data", "catalogs", "candidates.csv")) as f:
            import csv
            for row in csv.DictReader(f):
                if row["name"].split("_")[0].lower() in name.lower():
                    period = float(row["period_d"])
                    break
        print(f"\n=== Testing {name} (P={period:.4f}d) ===")
        t, mag, _ = extract_tess_lc(fpath)
        r = analysis_binary(t, mag, period)
        print(f"  Points: {r['n_pts']}, Rayleigh Z: {r['rayleigh_Z']:.1f}")
        print(f"  Depth: {r['primary_depth']:.4f} mag, Type: {r['eb_type']}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Eclipsing Beats v2")
    parser.add_argument("command", choices=["list", "download", "analyze", "scan", "catalog", "test"])
    parser.add_argument("--catalog", default=None)
    parser.add_argument("--outdir", default=None)
    parser.add_argument("--name", "-n")
    args = parser.parse_args()
    
    root = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
    if not args.catalog:
        args.catalog = os.path.join(root, "data", "catalogs", "candidates.csv")
    if not args.outdir:
        args.outdir = os.path.join(root, "data", "tess_lc")
    os.makedirs(args.outdir, exist_ok=True)
    
    cmds = {"list": cmd_list, "download": cmd_download,
            "analyze": cmd_analyze, "scan": cmd_scan, "catalog": cmd_catalog,
            "test": cmd_test}
    cmds[args.command](args)
