# Eclipsing Beats

Phase-fold analysis pipeline for eclipsing binaries, built on TESS data.

> 食双星相位折叠分析管线，基于 TESS 数据。

A methodological experiment: taking the Rayleigh test, von Mises fitting, and phase-folding tools developed for [AGN QPO analysis](https://github.com/eluckydog/u1-solar-modeling) and running them on the cleanest periodic signals in astronomy.

**Why?** AGN QPOs are quasi-periodic signals buried in red noise — every detection is a fight. Eclipsing binaries are the opposite: deterministic periods, clean light curves, well-understood physics. Same tools, vastly different signal-to-noise. The contrast is the experiment.

## Quick Start

```bash
git clone https://github.com/eluckydog/eclipsing-beats
cd eclipsing-beats
pip install numpy scipy astropy astroquery lightkurve

# List candidate targets
python code/eclipsing_beats_v2.py list

# Download TESS data for a target
python code/eclipsing_beats_v2.py download --name beta_Lyrae

# Analyze
python code/eclipsing_beats_v2.py analyze --name beta_Lyrae

# Test with sample data
python code/eclipsing_beats_v2.py test
```

## Dependencies

- `numpy`, `scipy` — numerical core
- `astropy` — FITS handling
- `astroquery.mast` — TESS sector coverage queries
- `lightkurve` — TessCut downloads (alternative: `tesscut` via `astroquery`)

## Pipeline

```
query_tess_sectors(ra, dec)     → MAST sector coverage
download_tess(ra, dec, ...)     → TessCut TPF download
extract_tess_lc(fits_path)      → Aperture photometry + sky subtraction
analysis_binary(t, mag, period) → Phase fold + Rayleigh test + von Mises fit + classification
epoch_drift_analysis(sectors)   → Multi-sector O-C timing
ls_periodogram(t, mag)          → Lomb-Scargle + Rayleigh period scan
```

## Methodology

| Step | Method | Purpose |
|------|--------|---------|
| Period detection | Lomb-Scargle + Rayleigh Z | Find/confirm period via phase-fold significance |
| Light curve fit | von Mises mixture (2 components) | Measure primary/secondary eclipse depth & width |
| Classification | Peak width ratio & separation | EA (detached) vs EB (semidetached) vs EW (contact) |
| Timing variation | Sector-by-sector O-C | Detect period drift across years |
| Unknown period scan | LS grid → Rayleigh re-scoring | Blind detection without prior period |

## First Run Results (6 targets, 38 TESS sectors)

| Target | Type | Vmag | Rayleigh Z | Classification | Notes |
|--------|------|------|-------------|----------------|-------|
| β Lyrae | EB | 3.4 | **371–1125** | EB ✅ | Method validated |
| Algol | EA | 2.1 | 16–300 | EA misclass ❌ | Saturated (too bright) |
| V444 Cyg | EB | 8.0 | 0.6–53 | EB ✅ | Genuinely shallow (WR wind) |
| TX Her | EA | 7.4 | 0.7–51 | EA misclass ❌ | Aperture issue |
| YY Gem | EA | 9.1 | 1–18 | EA misclass ❌ | Aperture issue |
| VW Cep | EW | 7.3 | ~0 | — ❌ | Completely saturated |

**Key insight:** TESS TPFs saturate for stars V < 8. EA-type narrow eclipses need template matching, not von Mises fitting. These are code refinements, not methodological failures.

## Sample Data

`sample/Algol_S18.fits` — one TESS cutout (19 MB) for testing.

Full data (38 sectors, ~4.5 GB) can be regenerated via:
```bash
python code/eclipsing_beats_v2.py download --name Algol
python code/eclipsing_beats_v2.py download --name beta_Lyrae
# ... etc
```

## Project Structure

```
eclipsing-beats/
├── code/
│   └── eclipsing_beats_v2.py      # Full pipeline (~400 lines)
├── data/
│   └── catalogs/candidates.csv    # 7 known EBs with TESS sectors
├── dimensions/
│   └── 01_eclipsing_binaries.md   # Methodology dimensions doc
├── docs/
│   ├── RESULTS_ROUND1.md          # First run detailed report
│   └── README.zh.md               # Chinese project description
├── sample/
│   └── Algol_S18.fits             # One TESS cutout for testing
├── results/                       # Output directory (generated)
├── .gitignore
├── LICENSE                        # MIT
└── README.md
```

## License

MIT

## Related

- [U(1) Solar Modeling](https://github.com/eluckydog/u1-solar-modeling) — parent project (solar cycle as U(1) phase)
- [AGN Beats](https://github.com/eluckydog/agn-beats) — sibling project (same tools on AGN QPOs)

## Beyond Eclipsing Binaries: U(1) Phase Analysis Across Astrophysics

See [`docs/U1_APPLICATIONS.md`](docs/U1_APPLICATIONS.md) for a systematic survey of 11 astrophysical domains where this U(1) toolkit (Rayleigh test, Hilbert phase, von Mises fitting, phase folding) can be applied, including:

| Domain | Tool | Data | Feasibility |
|--------|------|------|-------------|
| **TDE QPEs** | LS + Rayleigh + Hilbert | ZTF/XMM-Newton | 🟢 Best new target |
| **CV superhumps** | Hilbert phase + Rayleigh Z | ZTF/TESS | 🟢 Clean signal |
| **Magnetar QPOs** | Rayleigh + window correction | Fermi/HEASARC | 🟡 Few events |
| **Pulsars** | Rayleigh Z (standard) | CHIME/ATNF | 🔵 Already solved |
| **BBH precession (GW)** | Hilbert phase | GWOSC | 🟡 Early stage |
| **Stellar rotation** | Z decay rate → spot lifetime | Kepler/TESS | 🟢 Novel diagnostic |
| **X-ray binary QPOs** | Rayleigh + sliding window | RXTE/HEASARC | 🟡 Mature field |
| **FRB periodicity** | Rayleigh Z | CHIME catalog | 🔵 Standard |

Each entry includes: which tool fits, required data source, known barriers, and data access status (accessible vs blocked as of 2026-05-23).
