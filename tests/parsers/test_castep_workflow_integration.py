from pathlib import Path

import numpy as np
import pytest
from nomad.client import normalize_all
from nomad.datamodel import EntryArchive, EntryMetadata
from nomad.units import ureg
from nomad.utils import get_logger
from nomad_parser_magres.parsers.workflow import align_atom_indices
from nomad_simulations.schema_packages.general import Program, Simulation
from nomad_simulations.schema_packages.model_method import DFT
from nomad_simulations.schema_packages.model_system import ModelSystem
from nomad_simulations.schema_packages.outputs import Outputs, TotalForce
from nomad_simulations.schema_packages.particle_state import AtomState
from nomad_simulations.schema_packages.workflow import (
    GeometryOptimization,
    SinglePoint,
)

from nomad_oasis_schema_parser_plugin.parsers.parser import CCPNCMagresParser

LOGGER = get_logger(__name__)

_SI_MAGRES = """\
#$magres-abinitio-v1.0
[calculation]
calc_code CASTEP
calc_code_version 24.1
calc_xcfunctional PBE
calc_cutoffenergy 600.0 eV
[/calculation]
[atoms]
units lattice Angstrom
lattice 5.43 0.0 0.0 0.0 5.43 0.0 0.0 0.0 5.43
units atom Angstrom
atom Si Si 1 0.0 0.0 0.0
atom Si Si 2 1.3575 1.3575 1.3575
[/atoms]
[magres]
units ms ppm
ms Si 1 350.0 0.0 0.0 0.0 350.0 0.0 0.0 0.0 350.0
ms Si 2 350.0 0.0 0.0 0.0 350.0 0.0 0.0 0.0 350.0
[/magres]
"""

_SI_GEOMOPT_CASTEP = """\
 +-------------------------------------------------+
 | Welcome to Academic Release CASTEP version 24.1 |
 +-------------------------------------------------+

 ***************************** General Parameters ******************************
  
 type of calculation                            : geometry optimization
  
 *********************** Exchange-Correlation Parameters ***********************
  
 using functional                               : Perdew Burke Ernzerhof
  
 **************************** Basis Set Parameters *****************************
  
 plane wave basis set cut-off                   :   600.0000   eV
  
 ********************* Geometry Optimization Parameters ************************
  
 optimization method                            : BFGS
  
 *******************************************************************************

                           -------------------------------
                                      Unit Cell
                           -------------------------------
        Real Lattice(A)                      Reciprocal Lattice(1/A)
     5.5000000     0.0000000     0.0000000      1.1423973   0.0000000   0.0000000
     0.0000000     5.5000000     0.0000000      0.0000000   1.1423973   0.0000000
     0.0000000     0.0000000     5.5000000      0.0000000   0.0000000   1.1423973

                       Lattice parameters(A)       Cell Angles
                    a =      5.500000          alpha =   90.000000
                    b =      5.500000          beta  =   90.000000
                    c =      5.500000          gamma =   90.000000

                       Current cell volume =           166.375000       A**3

                           -------------------------------
                                     Cell Contents
                           -------------------------------
            xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
            x  Element    Atom        Fractional coordinates of atoms  x
            x            Number           u          v          w      x
            x----------------------------------------------------------x
            x  Si           1         0.000000   0.000000   0.000000   x
            x  Si           2         0.260000   0.260000   0.260000   x
            xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx

BFGS: finished iteration     0 with enthalpy= -1.04000000E+002 eV

Starting BFGS iteration          1 ...

                           -------------------------------
                                      Unit Cell
                           -------------------------------
        Real Lattice(A)                      Reciprocal Lattice(1/A)
     5.4300000     0.0000000     0.0000000      1.1571244   0.0000000   0.0000000
     0.0000000     5.4300000     0.0000000      0.0000000   1.1571244   0.0000000
     0.0000000     0.0000000     5.4300000      0.0000000   0.0000000   1.1571244

                       Lattice parameters(A)       Cell Angles
                    a =      5.430000          alpha =   90.000000
                    b =      5.430000          beta  =   90.000000
                    c =      5.430000          gamma =   90.000000

                       Current cell volume =           160.103007       A**3

                           -------------------------------
                                     Cell Contents
                           -------------------------------
            xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
            x  Element    Atom        Fractional coordinates of atoms  x
            x            Number           u          v          w      x
            x----------------------------------------------------------x
            x  Si           1         0.000000   0.000000   0.000000   x
            x  Si           2         0.250000   0.250000   0.250000   x
            xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx

Final energy, E             =  -105.500000     eV
Final free energy (E-TS)    =  -105.500000     eV
BFGS: finished iteration     1 with enthalpy= -1.05500000E+002 eV
Finished BFGS

===========================
BFGS: Final Configuration:
===========================

                           -------------------------------
                                      Unit Cell
                           -------------------------------
        Real Lattice(A)                      Reciprocal Lattice(1/A)
     5.4300000     0.0000000     0.0000000      1.1571244   0.0000000   0.0000000
     0.0000000     5.4300000     0.0000000      0.0000000   1.1571244   0.0000000
     0.0000000     0.0000000     5.4300000      0.0000000   0.0000000   1.1571244

                       Lattice parameters(A)       Cell Angles
                    a =      5.430000          alpha =   90.000000
                    b =      5.430000          beta  =   90.000000
                    c =      5.430000          gamma =   90.000000

                       Current cell volume =           160.103007       A**3

                           -------------------------------
                                     Cell Contents
                           -------------------------------
            xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
            x  Element    Atom        Fractional coordinates of atoms  x
            x            Number           u          v          w      x
            x----------------------------------------------------------x
            x  Si           1         0.000000   0.000000   0.000000   x
            x  Si           2         0.250000   0.250000   0.250000   x
            xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx

BFGS: Final Energy = -105.500000 eV
BFGS: Final Free Energy (E-TS) = -105.500000 eV
"""

_SI_NMR_CASTEP = """\
 +-------------------------------------------------+
 | Welcome to Academic Release CASTEP version 24.1 |
 +-------------------------------------------------+

 ***************************** General Parameters ******************************
  
 type of calculation                            : magnetic resonance
  
 *********************** Exchange-Correlation Parameters ***********************
  
 using functional                               : Perdew Burke Ernzerhof
  
 **************************** Basis Set Parameters *****************************
  
 plane wave basis set cut-off                   :   600.0000   eV
  
 ********************** Magnetic Resonance Parameters **************************
  
 magres task                                    : NMR
  
 *******************************************************************************

                           -------------------------------
                                      Unit Cell
                           -------------------------------
        Real Lattice(A)                      Reciprocal Lattice(1/A)
     5.4300000     0.0000000     0.0000000      1.1571244   0.0000000   0.0000000
     0.0000000     5.4300000     0.0000000      0.0000000   1.1571244   0.0000000
     0.0000000     0.0000000     5.4300000      0.0000000   0.0000000   1.1571244

                       Lattice parameters(A)       Cell Angles
                    a =      5.430000          alpha =   90.000000
                    b =      5.430000          beta  =   90.000000
                    c =      5.430000          gamma =   90.000000

                       Current cell volume =           160.103007       A**3

                           -------------------------------
                                     Cell Contents
                           -------------------------------
            xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
            x  Element    Atom        Fractional coordinates of atoms  x
            x            Number           u          v          w      x
            x----------------------------------------------------------x
            x  Si           1         0.000000   0.000000   0.000000   x
            x  Si           2         0.250000   0.250000   0.250000   x
            xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx

Final energy, E             =  -105.500000     eV
Final free energy (E-TS)    =  -105.500000     eV
"""


def test_ccpnc_standalone_magres_keeps_default_workflow(tmp_path: Path):
    magres_file = tmp_path / 'si.magres'
    magres_file.write_text(_SI_MAGRES, encoding='utf-8')

    parser = CCPNCMagresParser()
    archive = EntryArchive(metadata=EntryMetadata(mainfile='si.magres'))
    parser.parse(str(magres_file), archive, LOGGER)

    assert archive.workflow2 is not None
    assert archive.workflow2.name == 'CCPNC Magres Processing'


def test_ccpnc_magres_links_companion_geomopt_and_nmr_workflows(tmp_path: Path):
    magres_file = tmp_path / 'si.magres'
    magres_file.write_text(_SI_MAGRES, encoding='utf-8')

    parser = CCPNCMagresParser()
    archive = EntryArchive(
        metadata=EntryMetadata(mainfile='02_nmr/si.magres', domain='dft')
    )
    parser.parse(str(magres_file), archive, LOGGER)

    # Build companion nomad-simulations archives (GeomOpt -> NMR)
    lat_init = np.eye(3) * 5.50
    lat_opt = np.eye(3) * 5.43

    geom_archive = EntryArchive(metadata=EntryMetadata(mainfile='01_opt/si.castep'))
    geom_sim = Simulation(program=Program(name='CASTEP', version='24.1'))
    g0 = ModelSystem(
        is_representative=False,
        particle_states=[
            AtomState(chemical_symbol='Si'),
            AtomState(chemical_symbol='Si'),
        ],
        positions=np.array([[0.0, 0.0, 0.0], [1.43, 1.43, 1.43]]) * ureg.angstrom,
        lattice_vectors=lat_init * ureg.angstrom,
        periodic_boundary_conditions=[True, True, True],
    )
    g1 = ModelSystem(
        is_representative=True,
        positions=np.array([[0.0, 0.0, 0.0], [1.3575, 1.3575, 1.3575]]) * ureg.angstrom,
        lattice_vectors=lat_opt * ureg.angstrom,
        periodic_boundary_conditions=[True, True, True],
    )
    geom_sim.model_system = [g0, g1]
    geom_archive.data = geom_sim
    geom_archive.workflow2 = GeometryOptimization()

    nmr_archive = EntryArchive(metadata=EntryMetadata(mainfile='02_nmr/si.castep'))
    nmr_sim = Simulation(program=Program(name='CASTEP', version='24.1'))
    n0 = ModelSystem(
        is_representative=True,
        particle_states=[
            AtomState(chemical_symbol='Si'),
            AtomState(chemical_symbol='Si'),
        ],
        positions=np.array([[0.0, 0.0, 0.0], [1.3575, 1.3575, 1.3575]]) * ureg.angstrom,
        lattice_vectors=lat_opt * ureg.angstrom,
        periodic_boundary_conditions=[True, True, True],
    )
    nmr_dft = DFT(type='NMR', name='NMR')
    nmr_sim.model_system = [n0]
    nmr_sim.model_method = [nmr_dft]
    nmr_sim.outputs = [Outputs(model_system_ref=n0, model_method_ref=nmr_dft)]
    nmr_archive.data = nmr_sim
    nmr_archive.workflow2 = SinglePoint(name='NMR')

    linked = parser.link_companion_workflows(
        logger=LOGGER,
        candidates=[
            ('01_opt/si.castep', geom_archive),
            ('02_nmr/si.castep', nmr_archive),
        ],
    )
    assert linked is True
    assert archive.workflow2.name == 'NMR Magres'
    assert archive.workflow2.method.nmr_method_ref is nmr_dft
    assert [t.name for t in archive.workflow2.tasks] == [
        'GeometryOptimization CASTEP',
        'NMR FirstPrinciples CASTEP',
    ]

    normalize_all(archive)
    nmr_sites = archive.results.properties.spectroscopic.nmr_sites
    assert len(nmr_sites) == 1
    assert nmr_sites[0].element == 'Si'
    expected_multiplicity = 2
    assert nmr_sites[0].multiplicity == expected_multiplicity


def test_end_to_end_castep_parser_and_ccpnc_magres_folder_dump(tmp_path: Path):
    castep_mod = pytest.importorskip('nomad_simulation_parsers.parsers.castep.parser')
    castep_parser = castep_mod.CASTEPParser(
        skip_if_magres_present=True,
        mainfile_contents_re=(
            r'\|\s*Welcome to\s+(?:Academic Release|Materials Studio)\s+CASTEP'
        ),
        mainfile_name_re=r'.*\.castep$',
    )

    opt_dir = tmp_path / '01_opt'
    nmr_dir = tmp_path / '02_nmr'
    opt_dir.mkdir()
    nmr_dir.mkdir()

    opt_file = opt_dir / 'si.castep'
    nmr_file = nmr_dir / 'si.castep'
    magres_file = nmr_dir / 'si.magres'
    opt_file.write_text(_SI_GEOMOPT_CASTEP, encoding='utf-8')
    nmr_file.write_text(_SI_NMR_CASTEP, encoding='utf-8')
    magres_file.write_text(_SI_MAGRES, encoding='utf-8')

    # With skip_if_magres_present=True:
    # - 01_opt/si.castep (GeomOpt) IS parsed as its own entry
    # - 02_nmr/si.castep (NMR with sibling si.magres) is NOT duplicated
    assert castep_parser.is_mainfile(
        str(opt_file),
        'text/plain',
        _SI_GEOMOPT_CASTEP.encode('utf-8'),
        _SI_GEOMOPT_CASTEP,
    )
    assert not castep_parser.is_mainfile(
        str(nmr_file),
        'text/plain',
        _SI_NMR_CASTEP.encode('utf-8'),
        _SI_NMR_CASTEP,
    )

    # Level 0: CASTEP parser parses 01_opt/si.castep
    opt_archive = EntryArchive(
        metadata=EntryMetadata(
            mainfile='01_opt/si.castep', entry_id='opt_entry_1', domain='dft'
        )
    )
    castep_parser.parse(str(opt_file), opt_archive, LOGGER)
    normalize_all(opt_archive)

    # Level 1: CCPNCMagresParser parses 02_nmr/si.magres, merges 02_nmr/si.castep
    # provenance into the SAME entry, and links 01_opt/si.castep as upstream GeomOpt
    magres_parser = CCPNCMagresParser()
    magres_archive = EntryArchive(
        metadata=EntryMetadata(
            mainfile='02_nmr/si.magres', entry_id='nmr_entry_2', domain='dft'
        )
    )
    magres_parser.parse(str(magres_file), magres_archive, LOGGER)

    # Merged DFT provenance from 02_nmr/si.castep is right inside the single entry
    assert len(magres_archive.data.outputs[0].total_energies) >= 1
    assert magres_archive.data.outputs[0].total_energies[0].value.to(
        'eV'
    ).magnitude == pytest.approx(-105.5)
    assert magres_archive.workflow2.name == 'NMR'

    # Now link the preceding GeomOpt entry in the same upload
    linked = magres_parser.link_companion_workflows(
        logger=LOGGER,
        candidates=[('01_opt/si.castep', opt_archive)],
    )
    assert linked is True

    normalize_all(magres_archive)
    assert magres_archive.workflow2.name == 'NMR Magres'
    expected_tasks = 2
    assert len(magres_archive.workflow2.tasks) == expected_tasks
    assert magres_archive.workflow2.tasks[0].name == 'GeometryOptimization CASTEP'
    assert magres_archive.workflow2.tasks[1].name == 'NMR CASTEP'
    raw_task_ref = magres_archive.workflow2.tasks[0].m_get('task')
    assert getattr(raw_task_ref, 'm_proxy_value', None) == (
        '../upload/archive/opt_entry_1#/workflow2'
    )
    assert len(magres_archive.results.properties.spectroscopic.nmr_sites) == 1


def _write_nmr_pair(tmp_path: Path, castep_text: str) -> Path:
    nmr_dir = tmp_path / '02_nmr'
    nmr_dir.mkdir()
    (nmr_dir / 'si.castep').write_text(castep_text, encoding='utf-8')
    magres_file = nmr_dir / 'si.magres'
    magres_file.write_text(_SI_MAGRES, encoding='utf-8')
    return magres_file


def _parse_magres_with_companion(magres_file: Path) -> EntryArchive:
    archive = EntryArchive(
        metadata=EntryMetadata(mainfile='02_nmr/si.magres', domain='dft')
    )
    CCPNCMagresParser().parse(str(magres_file), archive, LOGGER)
    return archive


@pytest.mark.integration
def test_same_stem_castep_with_different_polymorph_is_not_merged(tmp_path: Path):
    polymorph = _SI_NMR_CASTEP.replace(
        '0.250000   0.250000   0.250000',
        '0.500000   0.000000   0.500000',
    )
    assert polymorph != _SI_NMR_CASTEP
    magres_file = _write_nmr_pair(tmp_path, polymorph)
    archive = _parse_magres_with_companion(magres_file)

    assert archive.workflow2.name != 'NMR'
    for out in archive.data.outputs:
        assert all(
            te.value.to('eV').magnitude != pytest.approx(-105.5)
            for te in out.total_energies
        )


@pytest.mark.integration
def test_same_stem_castep_with_different_volume_is_not_merged(tmp_path: Path):
    other_volume = _SI_NMR_CASTEP.replace('5.4300000', '4.0000000').replace(
        '5.430000', '4.000000'
    )
    magres_file = _write_nmr_pair(tmp_path, other_volume)
    archive = _parse_magres_with_companion(magres_file)

    assert archive.workflow2.name != 'NMR'


def _sim_with_forces(
    symbols: list[str],
    frac: list[list[float]],
    forces: list[list[float]] | None = None,
) -> Simulation:
    lattice = np.eye(3) * 10.0
    ms = ModelSystem(is_representative=True)
    for symbol in symbols:
        ms.particle_states.append(AtomState(chemical_symbol=symbol))
    ms.positions = (np.asarray(frac, dtype=float) @ lattice) * ureg.angstrom
    ms.lattice_vectors = lattice * ureg.angstrom
    ms.periodic_boundary_conditions = [True, True, True]
    out = Outputs(model_system_ref=ms)
    if forces is not None:
        out.total_forces.append(
            TotalForce(value=np.asarray(forces, dtype=float) * ureg.eV / ureg.angstrom)
        )
    sim = Simulation(program=Program(name='CASTEP', version='24.1'))
    sim.model_system = [ms]
    sim.outputs = [out]
    return sim


@pytest.mark.unit
def test_total_forces_permuted_to_magres_order_for_non_alphabetical_elements():
    # CASTEP order C, H, O; magres order H, C, O (not alphabetical).
    castep_sim = _sim_with_forces(
        ['C', 'H', 'O'],
        [[0.5, 0.5, 0.0], [0.1, 0.0, 0.0], [0.2, 0.7, 0.3]],
        forces=[[1.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 3.0]],
    )
    magres_sim = _sim_with_forces(
        ['H', 'C', 'O'],
        [[0.1, 0.0, 0.0], [0.5, 0.5, 0.0], [0.2, 0.7, 0.3]],
    )
    perm = align_atom_indices(castep_sim, 0, magres_sim, 0)
    assert perm == [1, 0, 2]

    target = Outputs()
    CCPNCMagresParser._merge_castep_outputs(target, castep_sim.outputs[0], perm)
    merged = target.total_forces[0].value.to('eV/angstrom').magnitude
    np.testing.assert_allclose(
        merged, [[0.0, 2.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 3.0]]
    )


@pytest.mark.unit
def test_total_forces_skipped_when_atoms_cannot_be_aligned():
    castep_sim = _sim_with_forces(
        ['C', 'H'],
        [[0.5, 0.5, 0.0], [0.1, 0.0, 0.0]],
        forces=[[1.0, 0.0, 0.0], [0.0, 2.0, 0.0]],
    )
    target = Outputs()
    CCPNCMagresParser._merge_castep_outputs(target, castep_sim.outputs[0], None)
    assert target.total_forces == []


@pytest.mark.integration
def test_symlinked_companion_castep_is_not_merged(tmp_path: Path):
    real = tmp_path / 'elsewhere.castep'
    real.write_text(_SI_NMR_CASTEP, encoding='utf-8')
    nmr_dir = tmp_path / '02_nmr'
    nmr_dir.mkdir()
    (nmr_dir / 'si.castep').symlink_to(real)
    magres_file = nmr_dir / 'si.magres'
    magres_file.write_text(_SI_MAGRES, encoding='utf-8')

    archive = _parse_magres_with_companion(magres_file)
    assert archive.workflow2.name != 'NMR'
