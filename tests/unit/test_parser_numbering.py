from __future__ import annotations

from flexres.structures.parser import residue_label_number


class Residue:
    label_seq = 4


def test_residue_label_number_returns_gemmi_label_seq() -> None:
    assert residue_label_number(Residue()) == 4


def test_hydrogen_fallback_for_unknown_gemmi_element():
    import gemmi
    from flexres.structures.atoms import is_hydrogen

    atom = gemmi.Atom()
    assert atom.element.name == "X"
    for name in ("H", "1HG", "D2"):
        atom.name = name
        assert is_hydrogen(atom)
    atom.name = "CB"
    assert not is_hydrogen(atom)
    atom.name = "HG"
    atom.element = gemmi.Element("Hg")
    assert not is_hydrogen(atom)
