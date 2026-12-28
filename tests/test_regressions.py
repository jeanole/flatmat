"""Bugs that were found on real or reported parts, one test each."""

import dataclasses
import re
from pathlib import Path

import pytest
from handworked_parts import _cut
from OCP.BRepAlgoAPI import BRepAlgoAPI_Fuse
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace, BRepBuilderAPI_MakePolygon
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox, BRepPrimAPI_MakePrism
from OCP.gp import gp_Pnt, gp_Vec
from OCP.ShapeUpgrade import ShapeUpgrade_UnifySameDomain
from OCP.TopAbs import TopAbs_SOLID
from OCP.TopExp import TopExp_Explorer
from parts import Part, box_solid, make_solid, write_step

import flatmat as fm
from flatmat._topology import Face
from flatmat.cli import main

HANDWORKED = Path(__file__).parent / "data" / "handworked"


def _box(x, y, z, dx, dy, dz):
    return BRepPrimAPI_MakeBox(gp_Pnt(x, y, z), dx, dy, dz).Shape()


def _solid(shape):
    unify = ShapeUpgrade_UnifySameDomain(shape, True, True, True)
    unify.Build()
    return TopExp_Explorer(unify.Shape(), TopAbs_SOLID).Current()


@pytest.mark.parametrize("web", [19.0, 5.0, 2.5])
def test_a_narrow_frame_is_a_sheet(web):
    """No point of the 5 x 5 grid over the skin's bounding box lies on the frame."""
    frame = _solid(_cut(_box(0, 0, 0, 200, 200, 2), _box(web, web, -1, 200 - 2 * web, 200 - 2 * web, 4)))
    pattern = fm.unfold(fm.recognize(frame))
    assert pattern.thickness == pytest.approx(2.0)
    assert pattern.area == pytest.approx(200**2 - (200 - 2 * web) ** 2)


def test_a_narrow_flat_l_is_a_sheet():
    angle = _solid(_cut(_box(0, 0, 0, 300, 300, 2), _box(20, 20, -1, 300, 300, 4)))
    pattern = fm.unfold(fm.recognize(angle))
    assert pattern.thickness == pytest.approx(2.0)
    assert pattern.area == pytest.approx(300**2 - 280**2)


@pytest.mark.parametrize("width", [2.9, 3.0, 3.02, 6.0])
def test_a_tab_as_wide_as_the_sheet_is_thick(width):
    """jeanole/flatmat#14: the tab's side faces are the thickness apart, but no sharp bend."""
    plate = _solid(BRepAlgoAPI_Fuse(_box(0, 0, 0, 40, 80, 3), _box(-5, 30, 0, 5, width, 3)).Shape())
    sheet = fm.recognize(plate)
    assert sheet.thickness == pytest.approx(3.0)
    assert not sheet.bends


def _perforated(n, hole=6.0, pitch=10.0, t=2.0):
    def loop(x, y, w, h, back=False):
        polygon = BRepBuilderAPI_MakePolygon()
        corners = [(x, y), (x + w, y), (x + w, y + h), (x, y + h)]
        for cx, cy in reversed(corners) if back else corners:
            polygon.Add(gp_Pnt(cx, cy, 0.0))
        polygon.Close()
        return polygon.Wire()

    side = (n + 1) * pitch
    face = BRepBuilderAPI_MakeFace(loop(0, 0, side, side))
    for i in range(1, n + 1):
        for j in range(1, n + 1):
            face.Add(loop(i * pitch - hole / 2, j * pitch - hole / 2, hole, hole, back=True))
    return BRepPrimAPI_MakePrism(face.Face(), gp_Vec(0, 0, t)).Shape()


def test_recognize_does_not_compare_all_hole_walls_with_each_other(monkeypatch):
    """jeanole/flatmat#15: 3,600 plane faces took ~12 s, growing with the square."""
    calls = 0
    inside = Face.inside

    def counted(self, u, v):
        nonlocal calls
        calls += 1
        return inside(self, u, v)

    monkeypatch.setattr(Face, "inside", counted)
    sheet = fm.recognize(_perforated(15))
    assert sheet.thickness == pytest.approx(2.0)
    assert calls < 4 * len(sheet.faces)  # it was ~60 per face here


def test_the_flanges_of_a_split_bend_do_not_depend_on_how_its_lines_run():
    pattern = fm.unfold(fm.recognize(fm.load_step(HANDWORKED / "box_window.step")))
    split = next(b.id for b in pattern.bends if sum(bl.bend_id == b.id for bl in pattern.bend_lines) > 1)
    lines = list(pattern.bend_lines)
    i = max(i for i, bl in enumerate(lines) if bl.bend_id == split)
    lines[i] = dataclasses.replace(lines[i], p0=lines[i].p1, p1=lines[i].p0)

    def flanges(p):
        return next(b.flanges for b in fm.check(p).bends if b.bend_id == split)

    assert flanges(dataclasses.replace(pattern, bend_lines=tuple(lines))) == pytest.approx(flanges(pattern))


def test_axes_that_differ_in_the_last_bit_are_one_bend(tmp_path):
    """An L of 1/16 inch sheet whose bend is split by a window: the two bend faces' axes lie on a
    rounding boundary of the key bends are grouped by."""
    from flatmat.recognize import _group_key, _line_key

    a, b = (_line_key(gp_Pnt(0, y, 1.0), gp_Vec(1, 0, 0)) for y in (1.5874999999, 1.5875000001))
    ka, kb = (("cyl", *k, 1.588, 90.0, True) for k in (a, b))
    assert ka != kb
    assert _group_key({ka: []}, kb) == ka
    far = ("cyl", *_line_key(gp_Pnt(0, 1.6, 1.0), gp_Vec(1, 0, 0)), 1.588, 90.0, True)
    assert _group_key({ka: []}, far) == far


# ------------------------------------------------------------------------------ bend orders


@pytest.fixture(scope="module")
def box_flat():
    return fm.unfold(fm.recognize(box_solid(120, 80, 25, 2, 2, 0.5)))


def test_a_bend_left_out_of_the_order_is_unchecked(box_flat):
    plan = fm.plan_bends(box_flat, order=[1, 2, 3])
    assert plan.order == (1, 2, 3)
    assert plan.unchecked == (4,)


@pytest.mark.parametrize("order", [[1, 2, 3, 99], [1, 1, 2, 3, 4]])
def test_an_order_with_unknown_or_repeated_bends_is_an_error(box_flat, order):
    with pytest.raises(ValueError, match="bend"):
        fm.plan_bends(box_flat, order=order)


# ------------------------------------------------------------------------------ the command line


@pytest.fixture(scope="module")
def l_step(tmp_path_factory):
    path = str(tmp_path_factory.mktemp("cli") / "l.step")
    write_step(make_solid(Part("L", 2.0, 50, [40, 30], [(90, 2.0)])), path)
    return path


@pytest.mark.parametrize(
    "args, says",
    [
        (["-k", "2"], r"K-factor"),
        (["--solid", "5"], r"no solid 5"),
        (["--solid", "-1"], r"no solid -1"),
        (["--check", "--sequence", "1,x"], r"bad bend order"),
        (["--check", "--sequence", "7"], r"no bend 7"),
        (["--joggle-table", "missing.csv"], r"bad joggle table"),
    ],
)
def test_cli_errors_name_the_argument_at_fault(l_step, capsys, args, says):
    assert main(["unfold", l_step, *args]) == 2
    err = capsys.readouterr().err
    assert re.search(says, err)
    assert ("joggle table" in err) == ("--joggle-table" in args)
