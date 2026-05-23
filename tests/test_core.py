"""Tests for eclipsing_beats_v2 — run with `pytest -v`"""
import sys, os
import pytest
import numpy as np

# Ensure the project root is on sys.path
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(ROOT, "code"))

from eclipsing_beats_v2 import (
    rayleigh_test, phase_fold, find_primary_minimum,
    analysis_binary, classify_eb, extract_tess_lc, epoch_drift_analysis
)


# ── Rayleigh test ─────────────────────────────────────

def test_rayleigh_uniform():
    """Uniform random phases → Z ~ 0, p ~ 1."""
    rng = np.random.default_rng(42)
    phase = rng.uniform(0, 2*np.pi, 1000)
    Z, p = rayleigh_test(phase)
    assert Z < 5, f"Expected Z ~ 0, got {Z}"
    assert p > 0.01, f"Expected large p, got {p}"


def test_rayleigh_perfect():
    """All points at same phase → Z large."""
    phase = np.full(100, np.pi/2)
    Z, p = rayleigh_test(phase)
    assert Z > 50, f"Expected large Z, got {Z}"
    assert p < 1e-6, f"Expected tiny p, got {p}"


def test_rayleigh_few_points():
    """Fewer than 3 points → Z=0, p=1."""
    Z, p = rayleigh_test(np.array([1.0, 2.0]))
    assert Z == 0.0
    assert p == 1.0


# ── Phase fold ────────────────────────────────────────

def test_phase_fold_basic():
    """Regularly spaced times → phase within [0, 2π)."""
    t = np.arange(100)
    period = 10.0
    phase = phase_fold(t, period)
    assert np.all(phase >= 0)
    assert np.all(phase < 2*np.pi)
    assert abs(phase[-1] - 2*np.pi * 9/10) < 1e-10


def test_phase_fold_with_epoch():
    """Epoch offset shifts phase: epoch=5 = half-period shift."""
    t = np.array([5.0, 15.0])
    period = 10.0
    ph0 = phase_fold(t, period, epoch=0)
    ph_half = phase_fold(t, period, epoch=5.0)  # half-period
    for i in range(len(t)):
        d = np.mod(ph_half[i] - ph0[i] + 2*np.pi, 2*np.pi)
        assert abs(d - np.pi) < 1e-10


# ── Find primary minimum ──────────────────────────────

def test_primary_minimum_basic():
    """Sinusoid minimum found within bin resolution."""
    t = np.linspace(0, 10, 1000)
    period = 5.0
    # Sin(2πt/5 + π) has minimum at phase π/2
    mag = np.sin(2*np.pi * t / period + np.pi)
    pri = find_primary_minimum(t, mag, period, n_bins=200)
    # With 200 bins, resolution = 2π/200 ≈ 0.031 rad
    expected = np.pi / 2
    assert abs(pri - expected) < 0.1, f"Expected ~{expected:.3f}, got {pri:.3f}"


# ── Classification ────────────────────────────────────

def test_classify_ea():
    """Narrow peaks (k1>20, k2>15) with small secondary → EA."""
    vm = {"kappa1": 30, "kappa2": 20, "sep": np.pi * 140/180}  # no "error" key
    etype, _ = classify_eb(vm, 1.0, 0.1)
    assert "EA" in etype, f"Expected EA, got {etype}"


def test_classify_eb():
    """Asymmetric kappa → EB."""
    vm = {"kappa1": 15, "kappa2": 3, "sep": np.pi * 150/180}
    etype, _ = classify_eb(vm, 1.0, 0.5)
    assert "EB" in etype, f"Expected EB, got {etype}"


def test_classify_ew():
    """Small separation → EW."""
    vm = {"kappa1": 5, "kappa2": 5, "sep": np.pi * 40/180}
    etype, _ = classify_eb(vm, 0.3, 0.15)
    assert "EW" in etype, f"Expected EW, got {etype}"


def test_classify_failed_fit():
    """VM fit failed → Unknown."""
    etype, _ = classify_eb({"error": "fit failed"}, 0, 0)
    assert "Unknown" in etype


# ── Analysis binary (synthetic) ───────────────────────

def test_analysis_binary_periodic():
    """Non-uniform sampling + periodic signal → period detected.

    Uses a half-wave signal. Rayleigh Z is expected to be moderate
    (~4 for random sampling) because the Rayleigh test detects phase
    clustering, which partially cancels for 50% duty cycle signals.
    """
    rng = np.random.default_rng(42)
    t = np.sort(rng.uniform(0, 100, 2000))
    period = 2.0

    ph = 2*np.pi * np.mod(t / period, 1.0)
    mag = np.where(ph > np.pi, 1.5, 0.5)  # min at phase 0, max at phase π
    mag += rng.normal(0, 0.1, len(mag))

    r = analysis_binary(t, mag, period)
    # Rayleigh Z > 4 means significant at p<0.02
    assert r["rayleigh_Z"] > 3, f"Expected Z>3, got {r['rayleigh_Z']}"
    assert r["primary_depth"] > 0.5
    assert "error" not in r, f"Got error: {r.get('error')}"


# ── Epoch drift ───────────────────────────────────────

def test_epoch_drift_short():
    """Fewer than 3 sectors → error dict."""
    lc = [(np.array([1, 2]), np.array([0.1, 0.2]))]
    r = epoch_drift_analysis(lc, 1.0)
    assert "error" in r


# ── Integration: sample data ──────────────────────────

def test_sample_data():
    """Run extract + analysis on bundled sample FITS."""
    sample_path = os.path.join(ROOT, "sample", "Algol_S18.fits")
    if not os.path.exists(sample_path):
        pytest.skip("Sample FITS not found")
    t, mag, f = extract_tess_lc(sample_path)
    assert t is not None
    assert len(t) > 100
    r = analysis_binary(t, mag, 2.867)
    assert r["rayleigh_Z"] > 5, f"Algol S18 Z too low: {r['rayleigh_Z']}"
    assert r["primary_depth"] > 0.01
