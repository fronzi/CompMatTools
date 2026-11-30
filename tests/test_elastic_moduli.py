"""ElasticProperties.moduli against closed-form answers (a validation: nothing fitted).

Isotropic tensor from (K, G): C11 = K + 4G/3, C12 = K - 2G/3, C44 = G. Voigt, Reuss and
Hill averages must all return K and G, and the Poisson ratio (3K - 2G) / (6K + 2G).
Cubic tensor: K_V = K_R = (C11 + 2 C12)/3, G_V = (C11 - C12 + 3 C44)/5,
G_R = 5 (C11 - C12) C44 / (4 C44 + 3 (C11 - C12)).
"""

import numpy as np
import pytest

import compmattools


def cubic(c11, c12, c44):
    C = np.full((3, 3), c12, dtype=float)
    np.fill_diagonal(C, c11)
    out = np.zeros((6, 6))
    out[:3, :3] = C
    out[3:, 3:] = np.eye(3) * c44
    return out


@pytest.fixture(scope="module")
def elastic():
    return compmattools.load_tool("elastic_properties")


@pytest.mark.parametrize("K,G", [(100.0, 50.0), (160.0, 30.0), (40.0, 35.0)])
def test_isotropic_tensor_returns_K_and_G(elastic, K, G):
    m = elastic.moduli(cubic(K + 4 * G / 3, K - 2 * G / 3, G))
    for key in ("Voigt bulk modulus", "Reuss bulk modulus ", "Voigt-Reuss-Hill bulk modulus"):
        assert m[key] == pytest.approx(K, rel=1e-12)
    for key in ("Voigt shear modulus", "Reuss shear modulus", "Voigt-Reuss-Hill shear modulus"):
        assert m[key] == pytest.approx(G, rel=1e-12)
    assert m["Isotropic Poisson ratio"] == pytest.approx((3 * K - 2 * G) / (6 * K + 2 * G), rel=1e-12)


def test_cubic_tensor_matches_closed_forms(elastic):
    c11, c12, c44 = 240.0, 120.0, 90.0  # GPa, arbitrary anisotropic cubic case
    m = elastic.moduli(cubic(c11, c12, c44))
    assert m["Voigt bulk modulus"] == pytest.approx((c11 + 2 * c12) / 3, rel=1e-12)
    assert m["Reuss bulk modulus "] == pytest.approx((c11 + 2 * c12) / 3, rel=1e-12)
    assert m["Voigt shear modulus"] == pytest.approx((c11 - c12 + 3 * c44) / 5, rel=1e-12)
    assert m["Reuss shear modulus"] == pytest.approx(5 * (c11 - c12) * c44 / (4 * c44 + 3 * (c11 - c12)), rel=1e-12)
