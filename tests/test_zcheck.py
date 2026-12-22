import numpy as np
import pandas as pd
import pytest

from zcheck.common import agrees_with, velocity
from zcheck.linetest import BROAD, compare
from zcheck.spectra import WAVE, join_cameras
from zcheck.vizier import parse


def quasar(z, noise=0.4, lines=BROAD, seed=0):
    flux = np.ones(WAVE.size)
    for rest in lines.values():
        c = rest * (1 + z)
        flux += 1.5 * np.exp(-0.5 * ((WAVE - c) / (c * 2000 / 299792)) ** 2)
    return flux + np.random.default_rng(seed).normal(0, noise, WAVE.size), np.full(WAVE.size, noise**-2)


@pytest.mark.parametrize("true, wrong", [(1.9, 0.6), (1.2, 1.7), (2.5, 0.52), (1.8, 0.2)])
def test_right_redshift_wins_either_way_round(true, wrong):
    spec = quasar(true)
    assert compare(*spec, true, wrong)[0] == "a"
    assert compare(*spec, wrong, true)[0] == "b"


def test_strong_line_wings_never_give_the_wrong_answer():
    # in very clean spectra the wing of MgII can pass for Hb at the wrong redshift: undecided, not wrong
    for seed in range(5):
        assert compare(*quasar(1.9, noise=0.05, seed=seed), 1.9, 0.6)[0] != "b"


def test_no_lines_is_unclear():
    assert compare(*quasar(1.5, lines={}), 1.5, 0.8)[0] == "unclear"


def test_one_shared_line_is_unclear():
    # MgII at z=1 lands where CIV would be at z=2.613, and nothing else is seen
    z = 2799.0 * 2 / 1549.5 - 1
    assert compare(*quasar(1.0, lines={"MgII": 2799.0}), 1.0, z)[0] == "unclear"


def test_bad_pixels_are_ignored():
    flux, ivar = quasar(1.9)
    flux[1000:1010], ivar[2000:2050] = np.nan, 0
    assert compare(flux, ivar, 1.9, 0.6)[0] == "a"


def test_join_cameras_weights_overlap():
    spec = {f"{c}_FLUX": np.full(n, f) for c, n, f in (("B", 2751, 1.0), ("R", 2326, 3.0), ("Z", 2881, 3.0))}
    spec |= {f"{c}_IVAR": np.full(n, v) for c, n, v in (("B", 2751, 3.0), ("R", 2326, 1.0), ("Z", 2881, 1.0))}
    flux, ivar = join_cameras(spec)
    assert flux[0] == 1 and flux[2720] == pytest.approx(1.5) and ivar[2720] == 4 and flux[-1] == 3


def test_agrees_with():
    assert list(agrees_with([1.001, 0.5, 3.0, np.nan, -1], [1.0] * 5, [0.5] * 5)) == ["desi", "dr16q", "other", "none", "none"]


def test_velocity():
    assert velocity(1.1, 1.0) == pytest.approx(14989.6, abs=0.1)


def test_parse_vizier():
    text = "#x\na\tb\n \t \n----------\t--\n1 \t 2\n\n#y\na\tb\n \t \n----------\t--\n3\t4\n"
    assert parse(text).values.tolist() == [["1", "2"], ["3", "4"]]


@pytest.mark.parametrize("name, verdict", [("dr16q_redshift_corrections", "clear"), ("weak_candidates", "weak")])
def test_published_lists_are_consistent(name, verdict):
    c = pd.read_csv(f"catalogue/{name}.csv")
    assert c.desi_targetid.is_unique and not c.duplicated(["sdss_plate", "sdss_mjd", "sdss_fiber"]).any()
    assert (velocity(c.dr16q_z, c.desi_z) > 10000).all()
    assert not c.wu_shen_agrees_with.eq("desi").any() and not c.milliquas_agrees_with.eq("desi").any()
    assert c.lines_only_desi_z_explains.notna().all()
    eye = pd.read_csv("review/eye_check.csv")
    assert set(c.desi_targetid) == set(eye.desi_targetid[eye.verdict == verdict])
