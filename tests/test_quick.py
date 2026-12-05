"""The quick look's frame choice, the exposure colours and the telluric depth power, on made-up data."""

import os
import sys

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from triplespec_reducer import night as N                       # noqa: E402
from triplespec_reducer import quick as Q                       # noqa: E402
from triplespec_reducer import telluric as T                    # noqa: E402
from triplespec_reducer.pipeline import Options, Reducer       # noqa: E402


def frame(number, obj="X"):
    name = f"SPEC_{number:04d}.fits"
    return N.Frame(path=f"/raw/{name}", name=name, number=number, prefix="SPEC_", object=obj,
                   obstype="Object", exptime=2., airmass=1.2, ra=10., dec=-20., time="2023-10-30T00:00:00")


def test_numbers():
    assert Q._numbers("151-154,160") == {151, 152, 153, 154, 160}
    assert Q._numbers("7-3") == {3, 4, 5, 6, 7}
    assert Q._numbers("SPEC_0151.fits") is None


def test_match():
    fr = [frame(i, "HD196426" if i < 155 else "A0V_HD210501") for i in range(150, 160)]
    assert [f.number for f in Q.match(fr, ["151-153"])] == [151, 152, 153]
    assert [f.number for f in Q.match(fr, ["SPEC_0158.fits", "/raw/SPEC_0159.fits"])] == [158, 159]
    assert len(Q.match(fr, ["SPEC_015*.fits"])) == 10
    with pytest.raises(ValueError):
        Q.match(fr, ["999"])


def test_parse_bv():
    bv = Q._parse_bv(["7.74,7.73", "A0V_HIP2731=8.73,8.57"])
    assert bv[None] == (7.74, 7.73)
    assert bv["HIP2731"] == (8.73, 8.57)


def test_stale():
    def night(frames_a, std="S"):
        seqs = [N.Sequence(name="T", object="T", frames=frames_a, role="science", source="point",
                           pattern="ABBA", pairs=[], beams={}, standard=std),
                N.Sequence(name="S", object="S", frames=["s1"], role="standard", source="point",
                           pattern="ABBA", pairs=[], beams={}),
                N.Sequence(name="U", object="U", frames=["u1"], role="science", source="point",
                           pattern="ABBA", pairs=[], beams={}, standard="S")]
        return N.Night(raw_dir="", out_dir="", frames=[], flats_on=[], flats_off=[], arcs=[],
                       ignored=[], sequences=seqs)
    assert Q.stale(None, night(["a"])) == set()
    assert Q.stale(night(["a"]), night(["a"])) == set()
    assert Q.stale(night(["a"]), night(["a", "b"])) == {"T"}          # a new exposure


def test_exposure_colours():
    """One exposure redder than the others by 12% in one order is found and noted."""
    nspec, npix, orders = 4, 200, [3, 4, 5]
    spc = [[np.ones((nspec, 4, npix), dtype=np.float32) for _ in orders]]
    for j in range(len(orders)):
        spc[0][j][:, 1, :] = 100.
    spc[0][0][3, 1, :] *= 1.12                       # exposure 4, order 3
    L = dict(ospc=spc, orders=orders)
    r = Reducer.__new__(Reducer)
    r.base, r._scope = Options(scaleorder=5, flag_colour=5.0), None
    (spread, per), notes = r.exposure_colours(L, [f"e{i}.fits" for i in range(nspec)])
    assert spread["3"] > 8 and spread["4"] < 1e-6
    assert per[3]["3"] > 8
    assert len(notes) == 1 and notes[0].startswith("e3.fits")


def test_depth_power():
    """A correction made at airmass X1, raised to X2/X1, is the one made at X2."""
    aw = np.linspace(1.20, 1.40, 4001)
    tau = np.zeros_like(aw)
    for c in np.linspace(1.26, 1.36, 30):            # absorption lines, between clear stretches
        tau += 0.4 * np.exp(-0.5 * ((aw - c) / 2e-4) ** 2)
    trans1 = np.exp(-tau * 1.5)
    trans2 = np.exp(-tau * 1.3)
    resp = 2.0 + aw                                   # a smooth response
    w = aw[::4]
    tell1 = np.interp(w, aw, resp / trans1)
    tell2 = np.interp(w, aw, resp / trans2)
    at = np.exp(-tau)
    out, err, cont = T.depth_power(w, tell1, np.full_like(w, 1e-3), aw, at, 1.3 / 1.5)
    z = np.interp(w, aw, at) > 0.5
    assert np.max(np.abs(out[z] / tell2[z] - 1)) < 0.01
    assert np.max(np.abs(tell1[z] / tell2[z] - 1)) > 0.05           # it did need correcting
    same, _, _ = T.depth_power(w, tell1, np.ones_like(w), aw, at, 1.0)
    assert np.array_equal(same, tell1)


def test_read_standards(tmp_path):
    p = tmp_path / "stds.txt"
    p.write_text("# star  B  V  type\nHD210501  7.74 7.73\nA0V_HIP2731, 8.73, 8.57, A0V  # comment\n\n")
    s = N.read_standards(str(p))
    assert s[N.star_id("HD210501")]["B"] == 7.74
    assert s[N.star_id("HIP2731")] == dict(B=8.73, V=8.57, sptype="A0V", simbad="")
    p.write_text("HD1 7.7\n")
    with pytest.raises(ValueError):
        N.read_standards(str(p))


def test_match_by_object_name():
    fr = [frame(i, "HD196426" if i < 155 else "A0V_HD210501") for i in range(150, 160)]
    for f in fr:
        f.kind = "object"
    assert [f.number for f in Q.match(fr, ["hd 196426"])] == list(range(150, 155))
    assert [f.number for f in Q.match(fr, ["HD210501"])] == list(range(155, 160))     # without the A0V mark
    assert len(Q.match(fr, ["A0V_*"])) == 5
    with pytest.raises(ValueError, match="tsr list"):
        Q.match(fr, ["NGC1068"])


def test_likely_standards():
    fr = [frame(i, "HD196426" if i < 155 else "A0V_HD210501") for i in range(150, 160)]
    for f in fr:
        f.kind = "object"
    assert {f.object for f in Q.likely_standards(fr)} == {"A0V_HD210501"}


def _night(tmp=""):
    def seq(name, obj, frames, role, airmass=1.2, mjd=0.0):
        return N.Sequence(name=name, object=obj, frames=[f"SPEC_{i:04d}.fits" for i in frames], role=role,
                          source="point", pattern="ABBA", pairs=[], beams={}, airmass=airmass, mjd=mjd)
    seqs = [seq("HD196426", "HD196426", range(151, 155), "science", 1.32, 0.0),
            seq("A0V_HD210501_1", "A0V_HD210501", range(163, 167), "standard", 1.51, 0.02),
            seq("A0V_HD210501_2", "A0V_HD210501", range(194, 202), "standard", 1.62, 0.05),
            seq("A0V_HIP102633_1", "A0V_HIP102633", range(135, 139), "standard", 1.34, -0.01)]
    return N.Night(raw_dir="", out_dir=tmp, frames=[], flats_on=[], flats_off=[], arcs=[], ignored=[],
                   sequences=seqs)


def test_parse_named():
    assert Q._parse_named(["2", "HD191533=2.5"]) == {None: 2.0, "HD191533": 2.5}
    assert Q._parse_named(["135-138=7,3"], Q._bg) == {"135-138": (7.0, 3.0)}
    assert Q._parse_named(["HD196426=4"], int) == {"HD196426": 4}


def test_find_seqs_and_pair():
    n = _night()
    assert [s.name for s in Q.find_seqs(n, "163-166")] == ["A0V_HD210501_1"]
    assert [s.name for s in Q.find_seqs(n, "a0v_hd210501_2")] == ["A0V_HD210501_2"]
    assert len(Q.find_seqs(n, "HD 210501")) == 2                     # every visit
    with pytest.raises(ValueError):
        Q.find_seqs(n, "HD999999")
    Q.pair(n, ["HD196426=194-201"])
    assert n.seq("HD196426").standard == "A0V_HD210501_2"
    Q.pair(n, ["HD196426=HD210501"])                                  # the visit chosen as usual
    assert n.seq("HD196426").standard in ("A0V_HD210501_1", "A0V_HD210501_2")
    with pytest.raises(ValueError):
        Q.pair(n, ["HD196426"])


def test_settle_and_options():
    n = _night()
    per = {"apradius": {None: 1.5, "HD196426": 2.0}, "psbgstart": {"135-138": 7.0}}
    Q.settle(n, per)
    assert n.seq("HD196426").settings == {"apradius": 2.0}
    assert n.seq("A0V_HIP102633_1").settings == {"psbgstart": 7.0}
    o = Q.options(per=per)
    assert o.apradius == 1.5 and o.psbgstart == Options().psbgstart


def test_results_dir_and_default_out(tmp_path):
    raw = tmp_path / "night"
    raw.mkdir()
    out = Q.default_out(str(raw))
    assert out == os.path.join(str(raw), "tsr_quick")
    a = Q.results_dir(out, ["HD196426"])
    os.makedirs(a)
    b = Q.results_dir(out, ["HD196426"])
    assert a != b and os.path.dirname(a) == out and "HD196426" in os.path.basename(a)
    assert Q.results_dir(out, live=True) == os.path.join(out, "live")
    assert Q.work_dir(out) == os.path.join(out, "work")


def test_reduced_spectrum_is_not_a_frame(tmp_path):
    from astropy.io import fits
    p = tmp_path / "HD196426_tc_0151.fits"
    h = fits.Header({"OBJECT": "HD196426", "EXPTIME": 6.0})
    fits.writeto(p, np.zeros((5, 4, 20), np.float32), h)
    assert N.read_frame(str(p)).kind == "ignored"
    q = tmp_path / "SPEC_0151.fits"
    fits.writeto(q, np.zeros((8, 8), np.float32), fits.Header({"OBJECT": "HD196426", "FILENAME": "SPEC_0151.fits"}))
    assert N.read_frame(str(q)).kind != "ignored"


def test_scale_to_brightest_and_drop_faint():
    nspec, npix, orders = 4, 200, [4, 5]
    spc = [[np.ones((nspec, 4, npix), dtype=np.float32) for _ in orders]]
    for j in range(len(orders)):
        spc[0][j][:, 1, :] = np.array([100., 95., 60., 98.])[:, None]
    L = dict(ospc=spc, orders=orders)
    r = Reducer.__new__(Reducer)
    r.base, r._scope = Options(scaleorder=5), None
    lv = r.exposure_levels(L)
    assert np.allclose(lv, [100, 95, 60, 98])
