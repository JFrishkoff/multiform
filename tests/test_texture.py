import numpy as np
import pytest

from multiform.orientation import euler_to_matrix, random_orientations
from multiform.texture import (COMPONENTS, KernelODF, beta_fibre, component_fractions, cube_rd_fibre,
                               kernel_mean_random)


def test_kernel_normalisation_small_width_limit():
    """For small psi0, <K> -> psi0^3 / (8 sqrt(pi)): int_0^inf exp(-w^2/psi0^2) w^2/(2 pi) dw."""
    psi0 = np.radians(3.0)
    assert np.isclose(kernel_mean_random(3.0), psi0 ** 3 / (8 * np.sqrt(np.pi)), rtol=0.01)


def test_random_set_gives_unit_odf():
    g = random_orientations(60000, 11)
    odf = KernelODF(g, psi0_deg=10.0)
    rng = np.random.default_rng(5)
    eu = np.column_stack([rng.uniform(0, 90, 15), rng.uniform(0, 90, 15), rng.uniform(0, 90, 15)])
    f = odf.at_euler(eu)
    assert np.all(np.abs(f - 1.0) < 0.12), f
    # also at a special position (Cube: sample and crystal symmetry overlap)
    assert abs(odf.at_euler(np.array([0.0, 0.0, 0.0])) - 1.0) < 0.15


def test_odf_integrates_to_one():
    """Monte-Carlo integral over SO(3) of a sharp single-component ODF is 1."""
    g0 = euler_to_matrix(COMPONENTS['S'].euler)
    odf = KernelODF(np.repeat(g0[None], 3, axis=0), psi0_deg=8.0)
    probe = random_orientations(20000, 6)
    assert abs(odf.at_matrix(probe).mean() - 1.0) < 0.07


def test_single_component_peak_is_on_the_beta_fibre():
    g0 = euler_to_matrix(COMPONENTS['Copper'].euler)
    odf = KernelODF(g0[None], psi0_deg=7.0)
    b = beta_fibre(odf, phi2=[45.0])
    assert abs(b['phi1'][0] - 90.0) < 1.0 and abs(b['Phi'][0] - 35.26) < 1.0


def test_cube_rd_fibre_of_goss():
    odf = KernelODF(euler_to_matrix((0.0, 45.0, 0.0))[None], psi0_deg=7.0)
    f = cube_rd_fibre(odf)
    assert np.argmax(f['f']) == len(f['Phi']) - 1


def test_component_fractions():
    comps = ['Cube', 'Goss', 'Brass', 'S', 'Copper']
    g = np.stack([euler_to_matrix(COMPONENTS[c].euler) for c in comps] + [euler_to_matrix((20, 70, 10))])
    fr = component_fractions(g)
    for c in comps:
        assert np.isclose(fr[c], 1 / 6)
    assert np.isclose(fr['other'], 1 / 6)


@pytest.mark.parametrize('name', ['Cube', 'Goss'])
def test_random_texture_component_fractions(name):
    """Random texture: Cube and Goss (one variant each, no overlap with other balls) occupy
    24 symmetric 15-deg balls of SO(3), i.e. 24 (w - sin w) / pi = 0.02290 with w = 15 deg."""
    w = np.radians(15.0)
    expected = 24 * (w - np.sin(w)) / np.pi
    fr = component_fractions(random_orientations(100000, 7))
    assert abs(fr[name] - expected) < 0.05 * expected
