## Methodology: U(1) Phase Analysis in Astrophysics

This pipeline is built on a toolkit that treats periodic and quasi-periodic signals in astronomy as **U(1) (circular) phase problems**. The core idea: fold data at a candidate period, map each observation to an angle on the unit circle, and use circular statistics (Rayleigh test, von Mises distribution, Hilbert phase) to quantify significance and structure.

### The Toolkit

| Tool | What it does | When it works | When it doesn't |
|------|-------------|---------------|-----------------|
| **Rayleigh Z test** | Phase-fold + vector sum → significance | Known period, clean periodic signal | Tiny duty cycles (eclipses, transits); phase-random bursts |
| **Hilbert instantaneous phase** | Extract phase from narrowband signal | Continuous, quasi-periodic | Gapped data; broadband noise |
| **von Mises mixture** | Fit circular distributions to folded data | Multi-peak structure (e.g., primary + secondary eclipse) | Non-periodic or heavily distorted peaks |
| **Lomb-Scargle + Rayleigh re-scoring** | Blind period search via LS, then verify with Rayleigh | Sparse but significant periodic signals | Red-noise dominated (AGN QPO, magnetars) |
| **Phase-fold light curve** | Fold at known period, bin into phase bins | Clean, well-sampled periodic data | Strong aperiodic variability |

Each tool has edge cases. The value is in the **combination**: LS finds candidates, Rayleigh scores significance, von Mises characterizes the shape, Hilbert tracks phase drift.

### Where This Applies

Below is a systematic survey of astrophysical phenomena where U(1) phase analysis can contribute. Each entry includes: what to look for, which tool fits, required data, and known obstacles.

---

#### 1. 🌟 Pulsars — Rotation-driven radio/γ-ray emission

U(1) application is **standard practice** — pulsar timing is the original phase analysis. The Rayleigh test was invented for pulsars.

- **Signal**: Radio pulses (or γ-ray photons) phase-folded at the rotation period
- **Tools**: Rayleigh Z (pulse significance), von Mises (pulse profile shape), phase folding
- **Data**: Radio timing solutions (Jodrell Bank, Parkes, CHIME) — ephemerides ready
- **Barrier**: Timing noise (glitches, spin-down irregularities) breaks the strict periodicity → need local epoch refitting
- **Opportunity**: Use Rayleigh Z as a **model-free glitch detector** — a sudden Z drop signals timing interruption
- **Data access**: ⚠️ Most pulsar catalogs (ATNF, EPN) are freely accessible

---

#### 2. 💥 Magnetar QPOs (SGR giant flares)

Some magnetar giant flares show quasi-periodic oscillations (QPOs) at 18–2000 Hz, lasting only a few seconds. Rayleigh + window function can test their statistical significance.

- **Signal**: QPO peaks in the power spectrum of X-ray flare light curves
- **Tools**: Rayleigh Z with window function correction
- **Data**: RXTE, Fermi GBM, Swift BAT — all archival
- **Barrier**: (1) Very few events (~5 flares with clear QPOs). (2) Short duration ⇒ few cycles. (3) Window function from the flare envelope dominates the periodogram
- **Status**: Marginal detections from SGR 1806−20 and SGR 1900+14; U(1) methods could improve significance assessment
- **Data access**: ⚠️ Fermi GBM (HEASARC TAP) is accessible; time-tagged event data via FTP

---

#### 3. 💫 Tidal Disruption Events — Quasi-Periodic Eruptions (QPEs)

A subset of TDEs shows periodic X-ray eruptions on timescales of hours. The mechanism is debated (accretion instabilities? orbiting object?), and the periodicity is never exact.

- **Signal**: X-ray flux modulation at ~1-10 hr periods, lasting months
- **Tools**: Lomb-Scargle → Rayleigh Z re-scoring, Hilbert phase for period drift tracking
- **Data**: eROSITA, XMM-Newton, ASAS-SN, ZTF
- **Barrier**: (1) Only ~10 confirmed QPEs known. (2) Periods drift by ~10% over months → simple Rayleigh fold fails. (3) Duty cycle is low (~50% of observations catch an eruption)
- **Opportunity**: Hilbert instantaneous phase is well-suited for detecting **systematic period evolution** — the drift itself is the diagnostic
- **Status**: ZTF TA P delivers optical + CRTS archival — the problem is **event count**, not data access
- **Data access**: 🔓 ZTF TAP is accessible, ASAS-SN is **blocked**

---

#### 4. 🪐 Exoplanet Transits — Transit timing + period confirmation

Phase folding is standard for transit detection (Box-fitting Least Squares). Rayleigh test can verify periodicity independently.

- **Signal**: Periodic dips in stellar light curves
- **Tools**: Phase folding, Rayleigh Z (for period confirmation), Hilbert phase (for TTV - transit timing variations)
- **Data**: TESS, Kepler, K2 — all available via MAST
- **Barrier**: (1) Transit duty cycle is ~1% — Rayleigh vector sum is dominated by non-transit phases. (2) Rayleigh Z is weak unless the transit is deep. (3) BLS is already optimal — Rayleigh adds little for ground truth
- **Best use**: Rayleigh Z as a **cross-check** after BLS detection, not as a primary finder
- **Data access**: 🔓 TESS = accessible, Kepler = accessible

---

#### 5. 🔄 Cataclysmic Variables — Orbital + superhump periods

CVs are close binaries with mass transfer. Their light curves contain orbital periods, superhumps (slightly longer), and flickering. The signal is clean and persistent.

- **Signal**: Orbital modulation (few hours), + superhump variation (few % longer)
- **Tools**: Rayleigh Z → confirm orbital period, Hilbert phase → track superhump excess
- **Data**: ZTF, CRTS, TESS, Kepler
- **Barrier**: (1) Superhumps decay and shift in period — requires windowed Hilbert. (2) Flickering noise at 1-10%. (3) ZTF cadence (~3 days) undersamples short periods
- **Opportunity**: Rayleigh Z is extremely effective for orbital periods (Z ≫ 100). Superhump tracking via Hilbert phase is a natural match
- **Status**: Well-studied population (>1000 CVs known); the tool would add **systematic** rather than discovery
- **Data access**: 🔓 ZTF TAP, TESS = open; CRTS files = **blocked** (timeout / 404)

---

#### 6. 🌊 Asteroseismology — Solar-like oscillations

Stellar p-mode oscillations at µHz frequencies are detected via LS periodograms. Rayleigh Z can serve as a significance booster.

- **Signal**: Multi-modal oscillations at ~100–3000 µHz
- **Tools**: LS → Rayleigh re-scoring, phase folding (per mode)
- **Data**: Kepler long-cadence (30 min), TESS 2-min (limited)
- **Barrier**: (1) Dense mode spectrum — hundreds of overlapping peaks. (2) LS is already standard (S/N > 1 is good enough). (3) Rayleigh Z adds little when LS S/N is already strong
- **Best use**: Rayleigh Z as a **decision boundary** for marginal detections (LS power ambiguous, Z > 10 confirms periodicity)
- **Data access**: 🔓 Kepler/TESS = open

---

#### 7. 🕳️ Black Hole Binary Orbital Precession (GWs)

BBH mergers show orbital precession (relativistic spin-orbit coupling), encoded as phase modulation in gravitational wave signals.

- **Signal**: GW phase (from numerical relativity or IMRPhenom/SEOBNR waveforms)
- **Tools**: Hilbert instantaneous phase → extract precession envelope → Rayleigh test on precession period
- **Data**: GWOSC event data (O1–O4), or numerical relativity waveforms
- **Barrier**: (1) Precession is visible in only ~10% of detected events (high spin-orbit misalignment). (2) GWOSC event API returns 404 for bulk queries — must manually download the O3 catalog. (3) Data volume is manageable
- **Data access**: ⚠️ GWOSC main API accessible; event list API **blocked** (returns 404)

---

#### 8. ☀️ Stellar Rotation — Spot modulation

Starspots produce rotational modulation in photometric light curves. Rayleigh test = clean period confirmation.

- **Signal**: Sinusoidal variation at rotation period (days to weeks)
- **Tools**: LS → Rayleigh, phase folding
- **Data**: Kepler, TESS, ZTF (for bright stars)
- **Barrier**: (1) Spot evolution (growth/decay) breaks strict periodicity. (2) Differential rotation splits the peak. (3) Rayleigh Z decreases with spot evolution rate
- **Opportunity**: Rayleigh Z **drop rate** can measure spot lifetime — a novel diagnostic
- **Data access**: 🔓 All accessible (Kepler, TESS, ZTF)

---

#### 9. 🌀 X-ray Binary QPOs (HFQPO, LFQPO)

Accreting black holes and neutron stars show kHz (HF) and Hz (LF) quasi-periodic oscillations. These are among the most studied QPO systems.

- **Signal**: Lorentzian peaks in power spectra at characteristic frequencies
- **Tools**: Rayleigh + LS (sliding window), Hilbert phase (for low-frequency QPOs with good S/N)
- **Data**: RXTE PCA archive (~15 years, best dataset); NICER (ongoing); AstroSat
- **Barrier**: (1) QPOs are broadband (Q ∼ 5–20), not sharp tones. (2) RXTE data is event mode (large files, complex processing). (3) HFQPOs are rare (~20 known sources)
- **Status**: The physics of HFQPOs is debated (disk resonance? Lense-Thirring precession?). Rayleigh Z could provide **model-free significance**, but the field already uses sophisticated Bayesian methods
- **Data access**: ⚠️ HEASARC TAP = accessible; HEASARC FTP = **blocked**

---

#### 10. 📡 Fast Radio Bursts (Repeaters)

Repeating FRBs may show periodically modulated activity (e.g., FRB 180916 at 16.35 days).

- **Signal**: Burst arrival times ± activity windows
- **Tools**: Rayleigh Z on burst arrival times (epoch folding at candidate period)
- **Data**: CHIME/FRB catalog (available), ASKAP, VLA
- **Barrier**: (1) Only ~30 repeaters known with activity modulation. (2) Sporadic bursting → many empty phase bins. (3) Rayleigh Z assumes **deterministic** periodicity — random burst phases weaken the signal
- **Opportunity**: Rayleigh Z is the **standard** FRB periodicity test (used by CHIME/FRB collaboration). Not novel, but proven
- **Data access**: 🔓 CHIME/FRB catalog = accessible (Canadian)(CHIME-related URLs are blocked individually but the catalog is on GitHub)

---

#### 11. 🔆 γ-Ray Burst QPOs

Some GRB prompt emission light curves show candidate QPOs at 50–500 Hz.

- **Signal**: Short-lived oscillations in γ-ray light curves
- **Tools**: LS + Rayleigh (short window), wavelet
- **Data**: Fermi GBM, BATSE
- **Barrier**: (1) Duration ∼ 0.1-1 s → <100 cycles. (2) Non-stationary background. (3) Statistical significance is notoriously hard — many claimed QPOs retracted
- **Status**: Rayleigh test with proper window function could **strengthen or reject** candidate detections
- **Data access**: ⚠️ Fermi GBM (HEASARC TAP) = accessible; BATSE = accessible (archival)

---

### Summary: Where U(1) Analysis Adds Most Value

| Domain | Novelty | Data access | Signal quality | Overall |
|--------|---------|-------------|----------------|---------|
| Pulsars | Low (standard) | 🔓 | 🌟🌟🌟🌟🌟 | Already solved |
| Magnetar QPOs | Medium | ⚠️ | 🌟🌟 | Niche |
| **TDE QPEs** | **High** | 🔓 | 🌟🌟🌟 | **Best new target** |
| Exoplanets | Low | 🔓 | 🌟🌟🌟🌟 | LS method better |
| **CV superhumps** | **High** | 🔓 | 🌟🌟🌟🌟🌟 | **P+Superhump tracking** |
| Asteroseismology | Low | 🔓 | 🌟🌟🌟🌟 | Overkill |
| BBH precession | Medium | ⚠️ | 🌟🌟🌟 | Early-stage |
| Stellar rotation | Medium | 🔓 | 🌟🌟🌟🌟 | Novel: Z decay as spot lifetime |
| XRB QPOs | Medium | ⚠️ | 🌟🌟🌟 | Mature field |
| FRB periods | Low | 🔓 | 🌟🌟 | Standard method |
| GRB QPOs | Medium | ⚠️ | 🌟 | Teasing signal from noise |

**Highest-potential targets for this exact tool stack:**

1. **CV superhump tracking** (Hilbert phase + Rayleigh Z) — cleanest non-trivial signal
2. **TDE QPE period evolution** (LS + Rayleigh + sliding Hilbert) — open physics question, sparsely tested
3. **Stellar rotation spot lifetime** (Z decay rate) — novel diagnostic, readily available data
4. **Magnetar QPOs** (Rayleigh + window correction) — small data, big physics, but few events

### Data Access Reality (as of 2026-05-23)

| Source | Status | Best for |
|--------|--------|----------|
| **ZTF TAP** | ✅ Accessible | CVs, stellar rotation, TDEs |
| **MAST (TESS/Kepler)** | ✅ Accessible | Exoplanets, CVs, asteroseismology, EBs |
| **NOAA SWPC API** | ✅ Accessible | Space weather (solar) |
| **HEASARC TAP** | ✅ Accessible | Magnetars, GRBs, X-ray binaries |
| **CHIME/FRB catalog** | ✅ Accessible (GitHub) | FRB periodicity |
| **ATNF pulsar catalog** | ✅ Accessible | Pulsars |
| | | |
| **HEASARC FTP** | ❌ Blocked | Bulk HEASARC data |
| **ASAS-SN** | ❌ Blocked (timeout) | CVs, stellar rotation, TDEs |
| **CRTS archival files** | ❌ Blocked (timeout/404) | CVs |
| **GWOSC event list API** | ❌ Blocked (404) | BBH, GWs |
| **Fermi GBM FTP** | ❌ Blocked | Magnetar QPOs, GRBs |
| **JSOC (SDO/HMI vector B)** | ❌ Needs email | Solar magnetic field |
| **HuggingFace datasets** | ❌ Blocked | ML-ready catalogs |

**Pattern:** TAP endpoints and REST APIs generally work. FTP sites, large file downloads, and authentication-gated sources are blocked.
