"""Vibronic line shape (compmattools.lineshape, tools/pl_lineshape.py) against closed forms. Validation.

1. One mode, T = 0: replica weights equal the Poisson distribution exp(-S) S^n / n!.
2. One mode, T > 0: weights equal exp(-S(2nb+1)) ((nb+1)/nb)^(n/2) I_n(2 S sqrt(nb(nb+1))) (both sides).
3. First moment of A(E) = E_ZPL - sum S_k hw_k at any T; Debye-Waller factor = exp(-sum S_k (2 n_k + 1)).
4. Two modes: the spectrum is the convolution of the one-mode spectra (the generating function factorises).
5. Absorption mirrors emission about the ZPL.
"""

import json

import numpy as np
import pytest

from compmattools import lineshape as L

S, HW, EZ = 2.5, 0.065, 1.945


def weights(E, A, ez, hw, n):
    de = E[1] - E[0]
    return np.array([A[np.abs(E - (ez - k * hw)) < hw / 2].sum() * de for k in n])


@pytest.mark.parametrize("T", [0.0, 300.0])
def test_single_mode_replicas_and_moments(T):
    E, A, info = L.lineshape([S], [HW], EZ, T=T, gamma=0.0002, de=0.00005)
    nb = float(L.bose(HW, T))
    n, w = L.replica_weights(S, nb, 12)
    assert np.max(np.abs(weights(E, A, EZ, HW, n) - w)) < 1e-3          # residual: Lorentzian tails, 0.4 %
    de = E[1] - E[0]
    assert np.sum(E * A) * de == pytest.approx(EZ - S * HW, abs=1e-4)
    assert info["debye_waller"] == pytest.approx(np.exp(-S * (2 * nb + 1)))


def test_two_modes_convolve():
    hw2, S2 = 0.170, 0.4
    E, A, _ = L.lineshape([S, S2], [HW, hw2], EZ, gamma=0.0005, de=0.0001, e_range=(-1.2, 0.3))
    E1, A1, _ = L.lineshape([S], [HW], 0.0, gamma=0.00025, de=0.0001, e_range=(-1.2, 0.3))
    E2, A2, _ = L.lineshape([S2], [hw2], 0.0, gamma=0.00025, de=0.0001, e_range=(-1.2, 0.3))
    conv = np.convolve(A1, A2, mode="full") * 1e-4
    x = np.arange(len(conv)) * 1e-4 + 2 * (-1.2)
    ref = np.interp(E - EZ, x, conv)
    assert np.max(np.abs(ref - A)) < 0.02 * A.max()


def test_absorption_mirrors_emission():
    E, Ae, _ = L.lineshape([S], [HW], EZ, gamma=0.001, de=0.0002, e_range=(-0.8, 0.8))
    _, Aa, _ = L.lineshape([S], [HW], EZ, gamma=0.001, de=0.0002, e_range=(-0.8, 0.8), emission=False)
    assert np.allclose(Aa[1:], Ae[1:][::-1], atol=1e-6 * Ae.max() + 1e-9) or \
        np.allclose(Aa, Ae[::-1], atol=1e-3 * Ae.max())


def test_tool_from_a_huang_rhys_summary(tmp_path):
    from compmattools.tools import pl_lineshape as pl

    (tmp_path / "hr.json").write_text(json.dumps({"results": {"S_modes": [S], "hbar_omega_modes_eV": [HW], "ZPL_eV": EZ}}))
    assert pl.main(["--hr-json", str(tmp_path / "hr.json"), "--sigma", "0", "--gamma", "0.001",
                    "--out", str(tmp_path / "pl"), "--json", str(tmp_path / "pl.json")]) == 0
    r = json.loads((tmp_path / "pl.json").read_text())["results"]
    assert r["debye_waller"] == pytest.approx(np.exp(-S))
    assert r["relaxation_energy_eV"] == pytest.approx(S * HW)
    # most intense replica of a Poisson with S = 2.5 is n = 2 (weights 0.21 / 0.26 / 0.21 at n = 1, 2, 3); the
    # E^3 factor favours higher energies but not enough to move it
    assert r["sideband_peak_eV"] == pytest.approx(EZ - 2 * HW, abs=0.003)
    assert (tmp_path / "pl.png").is_file() and (tmp_path / "pl.caveats.txt").is_file()
