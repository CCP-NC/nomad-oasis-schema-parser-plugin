import os

# Import first to register the plugin normalizer entry points, avoiding
# a circular import when CCPNCNormalizer is imported directly below.
import nomad.normalizing  # noqa: F401
import structlog
from nomad.datamodel import EntryArchive

from nomad_oasis_schema_parser_plugin.normalizers.normalizer import CCPNCNormalizer
from nomad_oasis_schema_parser_plugin.parsers.parser import CCPNCMagresParser

DATA_DIR = os.path.join(os.path.dirname(__file__), '..', 'data')


def get_logger():
    return structlog.get_logger('test')


def test_parser_read_magres_json():
    """Test parser can read magres and json and populate metadata correctly."""
    parser = CCPNCMagresParser()
    archive = EntryArchive()
    logger = get_logger()

    # Test parsing when accompanying json file is found
    magres_path = os.path.join(DATA_DIR, 'qe_generated.magres')
    parser.parse(magres_path, archive, logger)
    # Check some key metadata fields
    assert archive.data.ccpnc_metadata.material_properties.chemical_name == 'Kaolinite'
    assert (
        archive.data.ccpnc_metadata.publication_record.doi
        == '10.1016/j.clay.2018.12.013'
    )
    # Raw source data has 'pddl'; normalize_license() maps it to the
    # canonical ELN dropdown label.
    assert archive.data.ccpnc_metadata.ccpnc_record.license == 'PDDL v1.0'
    assert (
        archive.data.ccpnc_metadata.external_database_reference.external_database_reference_code
        == '1896953'
    )

    # Check number of atoms, elements, or other quantities
    sim = archive.data
    mat = sim.ccpnc_metadata.material_properties
    TOLERANCE = 1e-6
    # For Kaolinite, check elements and ratios
    assert set(mat.formula[i]['species'] for i in range(len(mat.formula))) == {
        'Al',
        'H',
        'O',
        'Si',
    }
    assert abs(sum(mat.elements_ratios) - 1.0) < TOLERANCE


def test_parser_read_magres_csv():
    """Test parser can read magres and csv and populate metadata correctly."""
    parser = CCPNCMagresParser()
    archive = EntryArchive()
    logger = get_logger()

    # Test parsing when accompanying csv file is found (json not found)
    magres_path = os.path.join(DATA_DIR, 'multi_upload_file1.magres')
    parser.parse(magres_path, archive, logger)
    # Check some key metadata fields
    assert archive.data.ccpnc_metadata.material_properties.chemical_name.startswith(
        '5-Hydroxy'
    )
    assert (
        archive.data.ccpnc_metadata.publication_record.doi == '10.1002/anie.201908914'
    )
    # Raw source data has 'pddl'; normalize_license() maps it to the
    # canonical ELN dropdown label.
    assert archive.data.ccpnc_metadata.ccpnc_record.license == 'PDDL v1.0'
    assert (
        archive.data.ccpnc_metadata.external_database_reference.external_database_reference_code
        == 'BINMEQ05'
    )


def test_parser_handles_qe_generated_magres_with_missing_metadata():
    """
    Test that the parser correctly extracts program name and version from
    a QE-GIPAW magres file with minimal/incomplete calculation metadata.
    """
    DATA_DIR = os.path.join(os.path.dirname(__file__), '..', 'data')
    magres_path = os.path.join(DATA_DIR, 'qe_generated.magres')

    parser = CCPNCMagresParser()
    archive = EntryArchive()
    logger = get_logger()

    parser.parse(magres_path, archive, logger)

    # The parser should set the program name and version correctly
    program = archive.data.program
    assert program.name == 'Quantum ESPRESSO'
    # For this test file, version should be extracted from calc_code ("QE-GIPAW 5.x")
    assert program.version == '5.x'


def test_normalizer_populates_nested_nmr_sites():
    """
    CCPNCNormalizer populates `results.properties.spectroscopic.nmr_sites` with
    one correlated per-site NMRSite combining magnetic shielding and EFG
    invariants, keyed by `site_label`, and preserves any pre-populated
    `atom_types` tags.
    """
    parser = CCPNCMagresParser()
    archive = EntryArchive()
    logger = get_logger()

    magres_path = os.path.join(DATA_DIR, 'multi_upload_file1.magres')
    parser.parse(magres_path, archive, logger)

    normalizer = CCPNCNormalizer()
    normalizer._populate_nmr_sites(archive, logger)

    nmr_sites = archive.results.properties.spectroscopic.nmr_sites
    assert len(nmr_sites) > 0

    first_three_labels = [site.site_label for site in nmr_sites[:3]]
    assert first_three_labels == ['H_1', 'H_2', 'H_3']

    first_site = nmr_sites[0]
    assert first_site.element == 'H'
    assert first_site.atom_index is not None
    assert first_site.multiplicity >= 1
    assert len(first_site.equivalent_atom_indices) == first_site.multiplicity
    assert first_site.atom_index == first_site.equivalent_atom_indices[0]
    assert first_site.magnetic_shielding_isotropy is not None
    assert first_site.magnetic_shielding_anisotropy is not None
    assert first_site.magnetic_shielding_asymmetry is not None
    assert first_site.magnetic_shielding_span is not None
    assert first_site.magnetic_shielding_skew is not None
    assert first_site.efg_vzz is not None
    assert first_site.efg_asymmetry is not None
    assert first_site.efg_cq is not None
    assert first_site.efg_cq_isotope == '2H'

    # Total multiplicity across unique sites must equal total atoms with NMR data
    n_atoms = len(archive.data.model_system[0].particle_states)
    assert sum(int(s.multiplicity) for s in nmr_sites) == n_atoms

    # Verify Cq = 0.23496477815245767 * Q(2H=2.86 mb) * Vzz(a.u.)
    vzz_au = first_site.efg_vzz.to('a_u_efg').magnitude
    cq_mhz = first_site.efg_cq.to('MHz').magnitude
    assert abs(cq_mhz - (0.23496477815245767 * 2.86 * vzz_au)) < 1e-5

    # Pre-populated atom_types should survive re-normalization
    first_site.atom_types = ['aromatic_H']
    normalizer._populate_nmr_sites(archive, logger)
    assert list(archive.results.properties.spectroscopic.nmr_sites[0].atom_types) == [
        'aromatic_H'
    ]
