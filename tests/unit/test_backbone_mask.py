import numpy as np
import pytest

from flexres.analysis.alignment import transform_residue
from flexres.analysis.comparisons import compare_residues
from flexres.analysis.metrics import backbone_relative_side_chain_rmsd
from flexres.analysis.regions import backbone_regions
from flexres.models import AlignmentResult, AtomCoordinates, ChainObservation, ResidueKey, ResidueObservation


def residue():
    return ResidueObservation(
        key=ResidueKey(pdb_id="REF1", model_id=1, chain_id="A", residue_number=7,
                       residue_name="ASP", uniprot_id="P1", uniprot_residue_number=7),
        atoms=AtomCoordinates(n=[0, 1, 0], ca=[0, 0, 0], c=[1, 0, 0], o=[2, 0, 0]),
        side_chain_heavy_atoms={"CB": [0, 0, 1], "OD1": [0, 1, 2], "OD2": [0, -1, 2]},
    )


def compare(ref, comp, cutoff=None, local=False):
    def chain(obs):
        return ChainObservation(pdb_id="TEST", model_id=1, chain_id="A", uniprot_id="P1", residues={7: obs})
    alignment = AlignmentResult(rotation=np.eye(3).tolist(), translation=[0, 0, 0],
                                global_ca_rmsd_angstrom=0, aligned_ca_count=1)
    return compare_residues(chain(ref), chain(comp), alignment, {7}, {}, mask_cutoff=cutoff, local_rmsd=local)


def test_rigid_residue_and_symmetric_names():
    ref = residue()
    mobile = transform_residue(ref, np.array([[0, 1, 0], [-1, 0, 0], [0, 0, 1]]), np.array([3, 4, 0]))
    side = mobile.side_chain_heavy_atoms
    side["OD1"], side["OD2"] = side["OD2"], side["OD1"]
    [row], skips = compare(ref, mobile, 2, True)
    assert not skips
    assert row.backbone_masked and row.backbone_mask_reason == "backbone_rmsd_above_cutoff"
    assert row.side_chain_rmsd_angstrom > 4
    assert row.sidechain_rmsd_backbone_relative_angstrom == pytest.approx(0, abs=1e-12)
    side["CB"][2] += 1
    assert backbone_relative_side_chain_rmsd(ref, mobile) == pytest.approx(1 / np.sqrt(3))


@pytest.mark.parametrize("cutoff,masked", [(None, False), (2.001, False), (2, False), (1.999, True), (0, True)])
def test_mask_boundary(cutoff, masked):
    ref = residue()
    mobile = transform_residue(ref, np.eye(3), np.array([2, 0, 0]))
    [row], _ = compare(ref, mobile, cutoff)
    assert row.backbone_rmsd_angstrom == row.side_chain_rmsd_angstrom == 2
    assert row.backbone_masked is masked
    assert row.backbone_mask_cutoff_angstrom == cutoff
    assert row.sidechain_rmsd_backbone_relative_angstrom is None


def test_partial_residues_and_degenerate_frame():
    ref = residue()
    mobile = transform_residue(ref, np.eye(3), np.array([3, 0, 0]))
    mobile.side_chain_heavy_atoms.clear()
    [row], [skip] = compare(ref, mobile, 2, True)
    assert skip.reason == "missing_side_chain_heavy_atoms"
    assert row.backbone_masked and row.side_chain_rmsd_angstrom is None
    assert row.sidechain_rmsd_backbone_relative_angstrom is None
    mobile = residue()
    mobile.atoms.o = None
    [row], [skip] = compare(ref, mobile, 2, True)
    assert skip.reason == "missing_backbone_atoms"
    assert row.backbone_rmsd_angstrom is None
    assert row.sidechain_rmsd_backbone_relative_angstrom == pytest.approx(0, abs=1e-12)
    mobile.atoms.n = None
    assert compare(ref, mobile, 2, True)[0] == []
    mobile = residue()
    mobile.atoms.n = [-1, 0, 0]
    assert backbone_relative_side_chain_rmsd(ref, mobile) is None


def test_regions_respect_gaps_chains_models_and_order():
    rows = [dict(comparison_pdb_id="EXP1", comparison_chain=c, comparison_model=m,
                 structure_source="experimental", uniprot_residue_number=i,
                 backbone_masked=i != 4, backbone_rmsd_angstrom=float(i))
            for c in "BA" for m in [2, 1] for i in [7, 5, 4, 3, 2]]
    regions = backbone_regions(rows)
    assert regions == backbone_regions(list(reversed(rows)))
    assert [(r["chain_id"], r["model_id"], r["region_start"], r["region_end"]) for r in regions] == [
        (c, m, start, end) for c in "AB" for m in [1, 2] for start, end in [(2, 3), (5, 5), (7, 7)]]
    assert regions[0]["number_of_residues"] == 2
    assert regions[0]["mean_backbone_rmsd"] == 2.5
    assert regions[0]["max_backbone_rmsd"] == 3


def test_aromatic_swaps_must_be_coupled_and_local_score_is_independent_of_mask():
    ref = residue()
    ref.key.residue_name = "PHE"
    ref.side_chain_heavy_atoms = {
        "CD1": [0, 1, 2], "CD2": [0, -1, 2], "CE1": [0, 1, 3], "CE2": [0, -1, 3]}
    mobile = ref.model_copy(deep=True)
    atoms = mobile.side_chain_heavy_atoms
    atoms["CD1"], atoms["CD2"] = atoms["CD2"], atoms["CD1"]
    assert backbone_relative_side_chain_rmsd(ref, mobile) == pytest.approx(np.sqrt(2))
    atoms["CE1"], atoms["CE2"] = atoms["CE2"], atoms["CE1"]
    [row], _ = compare(ref, mobile, local=True)
    assert not row.backbone_masked and row.backbone_mask_cutoff_angstrom is None
    assert row.side_chain_rmsd_angstrom == 0
    assert row.sidechain_rmsd_backbone_relative_angstrom == pytest.approx(0, abs=1e-12)


def test_global_score_handles_aspartate_swaps_without_removing_real_displacement():
    ref = residue()
    mobile = ref.model_copy(deep=True)
    atoms = mobile.side_chain_heavy_atoms
    atoms["OD1"], atoms["OD2"] = atoms["OD2"], atoms["OD1"]
    [row], _ = compare(ref, mobile)
    assert row.side_chain_rmsd_angstrom == 0
    atoms["CB"][2] += 1
    [row], _ = compare(ref, mobile)
    assert row.side_chain_rmsd_angstrom == pytest.approx(1 / np.sqrt(3))
