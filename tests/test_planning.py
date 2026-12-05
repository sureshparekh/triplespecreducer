"""The planner's rules and a target's own settings, on made-up frames (no data needed)."""

import os
import sys

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from triplespec_reducer import night as N                       # noqa: E402
from triplespec_reducer import pipeline as PL                   # noqa: E402


def frame(name, obj="X", lamp="", exptime=2.0):
    return N.Frame(path=name, name=name, number=1, prefix="P", object=obj, obstype="Object",
                   exptime=exptime, airmass=1.2, ra=10., dec=-20., time="2023-10-30T00:00:00", lamp=lamp)


def seq(name, airmass, mjd, ra=10., dec=-20., settings=None):
    return N.Sequence(name=name, object=name, frames=[], role="standard", source="point",
                      pattern="ABBA", pairs=[], beams={}, airmass=airmass, mjd=mjd, ra=ra, dec=dec,
                      settings=settings or {})


def test_star_id():
    assert N.star_id("A0V_HIP102633") == "HIP102633"
    assert N.star_id("HIP 2731") == N.star_id("A0V_HIP2731") == "HIP2731"
    assert N.star_id("HD 210501 A0V") == "HD210501"
    assert N.star_id("A0VX") == "A0VX"                  # not a mark: part of a name


def test_standards_marked():
    marked = {"HIP102633", "HIP2731"}
    assert N.is_standard([frame("a", "A0V_HIP102633")], marked)
    assert N.is_standard([frame("a", "HIP2731")], marked)          # the same star, unmarked
    assert not N.is_standard([frame("a", "HD191533", exptime=4)], marked)   # a bright science star
    # with no marks on the night, the old rule: catalogue names or short exposures
    assert N.is_standard([frame("a", "HD225200")], set())
    assert not N.is_standard([frame("a", "NGC134", exptime=180)], set())


def test_choose_arcs():
    arcs = [frame("h1", lamp="Hollow"), frame("h2", lamp="Hollow"), frame("o1", lamp="none"),
            frame("g1", lamp="Hg_Ar")]
    good, notes = N.choose_arcs(arcs)
    assert [f.name for f in good] == ["h1", "h2"]
    assert arcs[2].kind == "ignored" and "lamp off" in arcs[2].note
    assert arcs[3].kind == "ignored" and "Hg_Ar" in arcs[3].note
    assert notes and "2 arc frames were set aside" in notes[0]
    # no lamp recorded: every arc, as before
    plain = [frame("a1"), frame("a2")]
    assert N.choose_arcs(plain) == (plain, [])


def test_choose_standard():
    t = seq("T", 1.30, 100.0)
    near_time = seq("S1", 1.55, 100.01)                 # 0.25 airmass off, minutes away
    near_air = seq("S2", 1.34, 100.05)                  # within 0.1, an hour away
    best, note = N.choose_standard(t, [near_time, near_air])
    assert best.name == "S2" and note == ""
    best, note = N.choose_standard(t, [near_time])
    assert best.name == "S1" and "0.25" in note
    far = seq("S3", 1.31, 100.0, ra=60.)
    best, note = N.choose_standard(t, [far])
    assert "degrees away on the sky" in note
    # a standard close on the sky wins over a better airmass match far away
    best, note = N.choose_standard(t, [far, near_time])
    assert best.name == "S1"


def test_own_settings():
    n = N.Night(raw_dir="", out_dir="", frames=[], flats_on=[], flats_off=[], arcs=[], ignored=[],
                sequences=[seq("T", 1.3, 1.0), seq("S", 1.3, 1.0, settings={"psfradius": 4.0, "apradius": 2.0})])
    r = PL.Reducer.__new__(PL.Reducer)
    r.n, r.base, r._scope = n, PL.Options(scaleorder=4), None
    assert r.opt("S").psfradius == 4.0 and r.opt("S").scaleorder == 4
    assert r.opt("T").psfradius == 2.2
    assert "psfradius 2.2 / 4.0" in r.flux_mismatch("T", "S")
    assert r.flux_mismatch("T", "T") == ""
    with pytest.raises(ValueError, match="Unknown setting"):
        PL.with_settings(PL.Options(), {"psf_radius": 3})

    class Probe(PL.Reducer):
        @PL._scoped
        def inner(self, source):
            return self.o.psfradius

        @PL._scoped
        def outer(self, source):
            return self.o.psfradius, self.inner("S"), self.o.psfradius
    p = Probe.__new__(Probe)
    p.n, p.base, p._scope = n, PL.Options(), None
    assert p.outer("T") == (2.2, 4.0, 2.2)                # the standard's, then back to the target's
    assert p.o.psfradius == 2.2 and p._scope is None
