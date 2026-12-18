import csv
import json
import os
from typing import (
    TYPE_CHECKING,
)

import ase.data

if TYPE_CHECKING:
    from nomad.datamodel.datamodel import (
        EntryArchive,
    )
    from structlog.stdlib import (
        BoundLogger,
    )

import numpy as np
from nomad.config import config
from nomad.datamodel import EntryArchive
from nomad.datamodel.metainfo.workflow import Workflow
from nomad.units import ureg
from nomad_nmr_schema.schema_packages.schema_package import (
    ElectricFieldGradient,
    IndirectSpinSpinCoupling,
    IndirectSpinSpinCouplingFermiContact,
    IndirectSpinSpinCouplingOrbitalDiamagnetic,
    IndirectSpinSpinCouplingOrbitalParamagnetic,
    IndirectSpinSpinCouplingSpinDipolar,
    MagneticShielding,
    MagneticSusceptibility,
)
from nomad_nmr_schema.schema_packages.schema_package import (
    Outputs as NMROutputs,
)

# Import the original magres parser and NMR schema components
from nomad_parser_magres.parsers.parser import MagresParser
from nomad_parser_magres.parsers.workflow import (
    align_atom_indices,
    structures_match,
)

# from nomad_parser_magres.parsers.parser import MagresParser
from nomad_simulations.schema_packages.general import Program
from nomad_simulations.schema_packages.particle_state import AtomState
from runschema.run import Program as RunSchemaProgram
from runschema.run import Run as OldRun
from runschema.system import Atoms as RunSchemaAtoms
from runschema.system import System as RunSchemaSystem

# utility function used to get auxiliary files next to the `mainfile`
from nomad_oasis_schema_parser_plugin.parsers.utils.utils import (
    create_archive,
    find_all_files,
    get_files,
)
from nomad_oasis_schema_parser_plugin.schema_packages.eln_metadata import (
    CCPNCMetadataELN,
)
from nomad_oasis_schema_parser_plugin.schema_packages.metadata_sync_utilities import (
    create_ccpnc_metadata_from_dict,
    eln_dict_to_metadata_dict,
    populate_computed_material_properties,
)
from nomad_oasis_schema_parser_plugin.schema_packages.schema_package import (
    CCPNCMetadata,
)
from nomad_oasis_schema_parser_plugin.schema_packages.schema_package import (
    CCPNCSimulation as Simulation,
)

configuration = config.get_plugin_entry_point(
    'nomad_oasis_schema_parser_plugin.parsers:ccpnc_parser_entry_point'
)


def _copy_missing_masses(magres_sys, castep_sys) -> None:
    mass_by_sym = {
        ps.chemical_symbol: ps.mass
        for ps in (castep_sys.particle_states or [])
        if getattr(ps, 'mass', None) is not None
    }
    for ps in magres_sys.particle_states or []:
        if getattr(ps, 'mass', None) is None and ps.chemical_symbol in mass_by_sym:
            ps.mass = mass_by_sym[ps.chemical_symbol]


class CCPNCMagresParser(MagresParser):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        # Override the schema classes to use NMR schema for magnetic shielding
        self.mag_shielding = MagneticShielding
        self.e_field_gradient_class = ElectricFieldGradient
        self.indirect_spin_spin_couplings_class = IndirectSpinSpinCoupling
        self.indirect_spin_spin_couplings_fc_class = (
            IndirectSpinSpinCouplingFermiContact
        )
        self.indirect_spin_spin_couplings_orbital_d_class = (
            IndirectSpinSpinCouplingOrbitalDiamagnetic
        )
        self.indirect_spin_spin_couplings_orbital_p_class = (
            IndirectSpinSpinCouplingOrbitalParamagnetic
        )
        self.indirect_spin_spin_couplings_spin_class = (
            IndirectSpinSpinCouplingSpinDipolar
        )
        self.mag_susceptibility_class = MagneticSusceptibility
        self.magres_outputs_class = NMROutputs

    def parse_csv_metadata(
        self,
        filepath: str,
        target_filename: str,
        logger: 'BoundLogger',
        upload_root: str = None,
    ) -> dict | None:
        """Parse CSV file to extract metadata for a specific magres file.

        Args:
            filepath: Path to the magres file (used to locate CSV)
            target_filename: The filename to look for in CSV (e.g., 'ethanol.magres')
            logger: Logger instance
            upload_root: Upload raw root directory; when provided the search starts here
            so that a CSV placed anywhere in the upload (not just next to the mainfile)
            is found correctly.

        Returns:
            Dictionary with metadata matching JSON structure, or None if not found
        """
        # Look for CSV file
        try:
            csv_files = get_files(
                pattern='metadata_info.csv',
                filepath=filepath,
                deep=True,
                search_dir=upload_root,
            )
        except ValueError as e:
            logger.error(str(e))
            return None

        if not csv_files:
            logger.info('No CSV metadata file found')
            return None

        csv_file_path = csv_files[0]

        try:
            with open(csv_file_path, encoding='utf-8') as f:
                csv_reader = csv.DictReader(f)

                # Find the row matching magres filename
                for row in csv_reader:
                    if row.get('filename', '').strip() == target_filename:
                        # Helper function to convert empty strings to None
                        def clean_value(value):
                            """Convert empty/whitespace strings to None"""
                            if value is None:
                                return None
                            cleaned = value.strip()
                            return None if cleaned == '' else cleaned

                        # Construct metadata dict matching JSON structure
                        metadata_dict = {
                            'chemname': clean_value(row.get('chemname')),
                            'type': 'magres',
                            'version_metadata': {
                                'license': clean_value(row.get('license')),
                                'doi': clean_value(row.get('doi')),
                                'extref_type': clean_value(row.get('extref_type')),
                                'extref_code': clean_value(row.get('extref_code')),
                                'extref_other': clean_value(row.get('extref_other')),
                                'chemform': clean_value(row.get('chemform')),
                                'notes': clean_value(row.get('notes')),
                            },
                        }

                        return metadata_dict

                logger.warning(f'No entry found for {target_filename} in CSV file')
                return None

        except Exception as e:
            logger.error(f'Failed to read or parse CSV file {csv_file_path}: {e}')
            return None

    def populate_metadata_from_dict(
        self, metadata_dict: dict, calculation_params: dict, logger: 'BoundLogger'
    ) -> CCPNCMetadata:
        """Populate CCPNCMetadata from a dictionary (from JSON or CSV).

        Args:
            metadata_dict: Dictionary containing metadata
            calculation_params: Calculation parameters from magres file
            logger: Logger instance

        Returns:
            CCPNCMetadata object
        """

        return create_ccpnc_metadata_from_dict(
            metadata_dict, calculation_params, logger
        )

    def _get_mainfile_relative(self, archive: 'EntryArchive') -> str:
        """Return the upload-relative path of the current mainfile, falling back
        to basename when metadata.mainfile is unavailable (e.g. unit tests)."""
        rel = getattr(getattr(archive, 'metadata', None), 'mainfile', None)
        return rel if rel else self.basename

    @staticmethod
    def _infer_author_orcid(archive: 'EntryArchive') -> str | None:
        """Infer uploader/main-author ORCID from archive metadata if available."""
        meta = getattr(archive, 'metadata', None)
        main_author = getattr(meta, 'main_author', None)
        if main_author is None:
            return None
        for attr in ('orcid', 'orcid_id'):
            val = getattr(main_author, attr, None)
            if val:
                return str(val)
        return None

    def create_metadata_eln(
        self,
        archive: 'EntryArchive',
        logger: 'BoundLogger',
        linked_mainfiles: list[str] | None = None,
        file_name: str = 'metadata.archive.json',
    ) -> str | None:
        """
        Create an editable CCPNCMetadataELN archive (`metadata.archive.json` by
        default, or `<stem>_metadata.archive.json` for per-entry ELNs) pre-filled
        with upload-relative paths, default license, and author ORCID if available.
        """
        try:
            mainfile_rel = self._get_mainfile_relative(archive)
            targets = list(linked_mainfiles) if linked_mainfiles else [mainfile_rel]

            eln_entry = CCPNCMetadataELN()
            eln_entry.main_entry = targets[0]
            eln_entry.main_entries = targets
            eln_entry.license = 'CC BY 4.0'

            inferred_orcid = self._infer_author_orcid(archive)
            if inferred_orcid:
                eln_entry.orcid_id = inferred_orcid

            logger.info(
                f'Creating ELN {file_name} linked to {len(targets)} mainfile(s): '
                f'{targets[0]}'
            )

        except Exception as e:
            logger.error(f'Metadata object creation failed: {e}')
            import traceback

            logger.error(traceback.format_exc())
            return None

        try:
            reference = create_archive(
                entity=eln_entry,
                archive=archive,
                file_name=file_name,
                overwrite=False,
            )
            return reference
        except Exception as e:
            logger.error(f'Failed to create metadata ELN: {e}')
            import traceback

            logger.error(traceback.format_exc())
            return None

    def parse_eln_metadata(
        self,
        filepath: str,
        logger: 'BoundLogger',
        upload_root: str | None = None,
        archive: 'EntryArchive | None' = None,
    ) -> dict | None:
        """
        Parse metadata from an existing ELN archive.

        Resolution order:
        1. Per-entry `<stem>_metadata.archive.json` in the same directory as `filepath`
        2. Shared `metadata.archive.json` in the same directory as `filepath`
        3. Shared `metadata.archive.json` at `upload_root`
        """
        stem = os.path.splitext(self.basename)[0]
        per_entry_name = f'{stem}_metadata.archive.json'
        mainfile_rel = (
            self._get_mainfile_relative(archive) if archive else self.basename
        )

        candidates: list[tuple[str, bool]] = []
        per_entry_path = os.path.join(os.path.dirname(filepath), per_entry_name)
        if os.path.isfile(per_entry_path):
            candidates.append((per_entry_path, True))

        same_dir_shared = os.path.join(
            os.path.dirname(filepath), 'metadata.archive.json'
        )
        if os.path.isfile(same_dir_shared):
            candidates.append((same_dir_shared, False))

        if upload_root:
            root_shared = os.path.join(upload_root, 'metadata.archive.json')
            if os.path.isfile(root_shared) and root_shared != same_dir_shared:
                candidates.append((root_shared, False))

        for eln_file_path, is_per_entry in candidates:
            try:
                with open(eln_file_path) as f:
                    eln_data = json.load(f)

                data_section = eln_data.get('data', {})
                if not isinstance(data_section, dict):
                    continue

                if not is_per_entry:
                    linked_entries = list(data_section.get('main_entries') or [])
                    single_entry = data_section.get('main_entry')
                    if single_entry and single_entry not in linked_entries:
                        linked_entries.append(single_entry)

                    if linked_entries:
                        matched = any(
                            ref in (mainfile_rel, self.basename)
                            or os.path.basename(ref) == self.basename
                            for ref in linked_entries
                        )
                        if not matched:
                            logger.warning(
                                f"ELN '{eln_file_path}' targets {linked_entries} "
                                f"which does not match '{mainfile_rel}'"
                            )
                            continue

                metadata_dict = eln_dict_to_metadata_dict(data_section)
                logger.info(f'Successfully loaded metadata from ELN: {eln_file_path}')
                return metadata_dict

            except Exception as e:
                logger.error(f'Failed to parse ELN metadata from {eln_file_path}: {e}')
                import traceback

                logger.error(traceback.format_exc())

        return None

    def parse_json_file(
        self, filepath: str, logger: 'BoundLogger', upload_root: str = None
    ) -> CCPNCMetadata | None:
        """Parse the JSON file and extract relevant information with exact
        filename matching.

        Args:
            filepath: Path to the magres mainfile
            logger: Logger instance
            upload_root: Upload raw root directory; when provided the search starts here
            so that a JSON placed anywhere in the upload (not just next to the mainfile)
            is found correctly.
        """
        # Extract the base filename without extension
        base_filename = os.path.splitext(self.basename)[0]
        expected_json_filename = f'{base_filename}.json'

        logger.info(
            f"Looking for exact matching JSON file '{expected_json_filename}' "
            f'for magres file: {filepath}'
        )

        # First try exact filename matching
        try:
            magres_json_file = get_files(
                pattern=expected_json_filename,
                filepath=filepath,
                search_dir=upload_root,
            )
        except ValueError as e:
            logger.error(str(e))
            return None

        if not magres_json_file:
            logger.warning(
                'No JSON file found. If you have added a JSON file, please name it the '
                'same as its magres file.'
            )
            return None

        json_file_path = magres_json_file[0]
        logger.info(f'Found JSON file: {json_file_path}')

        try:
            with open(json_file_path) as f:
                magres_json_data = json.load(f)

            # Use the common populate method
            return self.populate_metadata_from_dict(
                metadata_dict=magres_json_data,
                calculation_params=None,  # JSON already has all data
                logger=logger,
            )

        except (OSError, json.JSONDecodeError) as e:
            logger.error(f'Failed to read or parse JSON file {json_file_path}: {e}')
            return None

    def parse_outputs_with_nmr_schema(
        self,
        simulation: Simulation,
        logger: 'BoundLogger',
    ) -> NMROutputs | None:
        """
        Parse the NMR outputs section using the NMR schema, focusing on magnetic
        shielding.
        This method combines the original magres parsing with the NMR schema.
        """
        # Initial validation
        if not self._validate_simulation_data(simulation, logger):
            return None

        # Get validated data
        model_system = simulation.model_system[-1]
        magres_data = self.magres_file_parser.get('magres')
        if not magres_data:
            logger.error('Could not find [magres] data block in magres file.')
            return None

        # Create outputs object with references
        outputs = NMROutputs(
            model_method_ref=(
                simulation.model_method[-1] if simulation.model_method else None
            ),
            model_system_ref=model_system,
        )

        # Parse all NMR quantities
        self._parse_all_nmr_quantities(outputs, magres_data, model_system, logger)

        return outputs

    def _validate_simulation_data(
        self, simulation: Simulation, logger: 'BoundLogger'
    ) -> bool:
        """Validate that simulation has the required model_system data."""
        if simulation.model_system is None or len(simulation.model_system) == 0:
            logger.error(
                'Could not find the ModelSystem that the outputs reference to.'
            )
            return False
        return True

    def _parse_all_nmr_quantities(
        self,
        outputs: NMROutputs,
        magres_data: dict,
        model_system,
        logger: 'BoundLogger',
    ) -> None:
        """Parse all NMR quantities and assign them to outputs."""
        atom_state_class = AtomState

        # Create parser context
        parser_context = {
            'magres_data': magres_data,
            'atom_state_class': atom_state_class,
            'model_system': model_system,
            'logger': logger,
        }

        # Define parsing configurations
        nmr_parsers = [
            {
                'method': 'parse_magnetic_shieldings',
                'output_attr': 'magnetic_shieldings',
                'log_name': 'magnetic shielding',
                'requires_filtering': False,
            },
            {
                'method': 'parse_electric_field_gradients',
                'output_attr': 'electric_field_gradients',
                'log_name': 'electric field gradient',
                'requires_filtering': False,
            },
            {
                'method': 'parse_indirect_spin_spin_couplings',
                'output_attr': 'indirect_spin_spin_couplings',
                'log_name': 'total indirect spin-spin coupling',
                'requires_filtering': True,
            },
            {
                'method': 'parse_indirect_spin_spin_couplings_fc',
                'output_attr': 'indirect_spin_spin_couplings_fermi_contact',
                'log_name': 'Fermi contact coupling',
                'requires_filtering': True,
            },
            {
                'method': 'parse_indirect_spin_spin_couplings_orbital_d',
                'output_attr': 'indirect_spin_spin_couplings_orbital_d',
                'log_name': 'orbital diamagnetic coupling',
                'requires_filtering': True,
            },
            {
                'method': 'parse_indirect_spin_spin_couplings_orbital_p',
                'output_attr': 'indirect_spin_spin_couplings_orbital_p',
                'log_name': 'orbital paramagnetic coupling',
                'requires_filtering': True,
            },
            {
                'method': 'parse_indirect_spin_spin_couplings_spin',
                'output_attr': 'indirect_spin_spin_couplings_spin_dipolar',
                'log_name': 'spin dipolar coupling',
                'requires_filtering': True,
            },
        ]

        # Parse standard NMR quantities
        for parser_config in nmr_parsers:
            self._parse_single_nmr_quantity(outputs, parser_context, parser_config)

        # Parse magnetic susceptibilities (different signature)
        self._parse_magnetic_susceptibilities(outputs, magres_data, logger)

    def _parse_single_nmr_quantity(
        self,
        outputs: NMROutputs,
        parser_context: dict,
        config: dict,
    ) -> None:
        """Parse a single NMR quantity based on configuration."""
        method = getattr(self, config['method'])

        # Call the parser method
        results = method(
            magres_data=parser_context['magres_data'],
            atom_state_class=parser_context['atom_state_class'],
            model_system=parser_context['model_system'],
            logger=parser_context['logger'],
        )

        # Filter results if needed
        if config['requires_filtering'] and results:
            results = [item for item in results if item is not None]

        # Assign results to outputs
        if results and len(results) > 0:
            setattr(outputs, config['output_attr'], results)
        else:
            parser_context['logger'].info(f'No {config["log_name"]} data found')

    def _parse_magnetic_susceptibilities(
        self,
        outputs: NMROutputs,
        magres_data: dict,
        logger: 'BoundLogger',
    ) -> None:
        """Parse magnetic susceptibilities (different method signature)."""
        mag_sus = self.parse_magnetic_susceptibilities(
            magres_data=magres_data, logger=logger
        )

        if len(mag_sus) > 0:
            outputs.magnetic_susceptibilities = mag_sus
        else:
            logger.info('No magnetic susceptibility data found')

    def parse_system_old(self, logger: 'BoundLogger', sec_run: OldRun):
        """
        Testing old run for preparing atoms for crystal structure viewing
        """
        sec_atoms = RunSchemaAtoms()
        sec_system = RunSchemaSystem()

        atoms_old = self.magres_file_parser.get('atoms', [])
        if not atoms_old:
            logger.error('Parse error - No atoms found in atoms object')
            return None

        # Store lattice_vectors and periodic boundary conditions
        lattice_vectors_old = np.reshape(np.array(atoms_old.get('lattice', [])), (3, 3))
        sec_atoms.lattice_vectors = lattice_vectors_old * ureg.angstrom
        pbc = (
            [True, True, True]
            if lattice_vectors_old is not None
            else [False, False, False]
        )
        sec_atoms.periodic = pbc

        # Storing atom positions and labels
        atoms_list = atoms_old.get('atom', [])
        if len(atoms_list) == 0:
            logger.error('No atom lists found in atoms object')
            return None
        atom_labels = []
        atom_positions = []
        for atom in atoms_list:
            atom_labels.append(atom[0])
            atom_positions.append(atom[3:])  # Ensure only x,y,z are taken
        sec_atoms.labels = atom_labels
        sec_atoms.positions = np.asarray(atom_positions, dtype=float) * ureg.angstrom

        # Add species (atomic numbers) based on labels
        try:
            sec_atoms.species = [
                ase.data.atomic_numbers.get(label, 0) for label in atom_labels
            ]
        except Exception as e:
            logger.error(f'Failed to assign species (atomic numbers) to atoms: {e}')

        sec_system.atoms = sec_atoms
        sec_run.system.append(sec_system)

    def _prepare_sample_and_sec_run(
        self, simulation, archive, logger, program_name, program_version
    ):
        # Create a sample class to populate results using normalizer
        class CCPNCSample:
            def __init__(self):
                self.elements = []
                self.chemical_formula = None
                self.name = None

        # Create ccpnc sample object without pre-populating elements
        ccpnc_sample = CCPNCSample()

        # Store sample data for normalizer
        archive._ccpnc_sample = ccpnc_sample

        # Prepare sec_run for system parsing
        sec_run = OldRun()
        self.parse_system_old(logger=logger, sec_run=sec_run)
        sec_run.program = RunSchemaProgram(
            name=program_name,
            version=program_version,
        )

        archive._ccpnc_sec_run = sec_run
        archive.run.append(sec_run)

    def _prepare_measurement_and_params(self, archive, calculation_params):
        class CCPNCMeasurement:
            def __init__(self):
                self.method_abbreviation = 'NMR'
                self.sample = []

            def m_xpath(self, path):
                """Mock m_xpath method that returns None for any path"""
                return None

        # Create ccpnc measurement object
        ccpnc_measurement = CCPNCMeasurement()

        # Store measurement data and calculation params for normalizer
        archive._ccpnc_measurement = ccpnc_measurement
        archive._ccpnc_calculation_params = calculation_params

    def _parse_and_attach_metadata(
        self, simulation, calculation_params, archive, logger
    ):
        # Derive the upload raw root once, from archive.metadata.mainfile (the relative
        # path within the upload) combined with the absolute mainfile path.
        # All metadata searches use this as their starting point so that metadata files
        # placed anywhere in the upload are found regardless of mainfile nesting depth.
        # This also keeps magres counting strictly within the current upload.
        mainfile_relative = getattr(archive.metadata, 'mainfile', None) or ''
        if mainfile_relative:
            depth = len(os.path.normpath(mainfile_relative).split(os.sep))
        else:
            depth = 1
        upload_root = os.path.normpath(os.path.join(self.mainfile, *(['..'] * depth)))

        ccpnc_metadata = None
        metadata_source = None

        # First, check if there's an existing ELN with metadata (per-entry or shared)
        eln_metadata_dict = self.parse_eln_metadata(
            filepath=self.mainfile,
            logger=logger,
            upload_root=upload_root,
            archive=archive,
        )
        if eln_metadata_dict:
            ccpnc_metadata = self.populate_metadata_from_dict(
                metadata_dict=eln_metadata_dict,
                calculation_params=calculation_params,
                logger=logger,
            )
            metadata_source = 'eln'
            logger.info('Using metadata from existing ELN entry')

        # If no ELN, check for JSON file (legacy bulk import)
        if not ccpnc_metadata:
            json_metadata = self.parse_json_file(
                filepath=self.mainfile, logger=logger, upload_root=upload_root
            )
            if json_metadata:
                ccpnc_metadata = json_metadata
                metadata_source = 'json'

        # If no JSON, check for CSV file (legacy bulk import)
        if not ccpnc_metadata:
            metadata_dict = self.parse_csv_metadata(
                filepath=self.mainfile,
                target_filename=self.basename,
                logger=logger,
                upload_root=upload_root,
            )
            if metadata_dict:
                ccpnc_metadata = self.populate_metadata_from_dict(
                    metadata_dict=metadata_dict,
                    calculation_params=calculation_params,
                    logger=logger,
                )
                metadata_source = 'csv'

        # Always ensure computable material properties (formula, stoichiometry,
        # elements_ratios) are populated from the parsed structure
        if ccpnc_metadata is None:
            ccpnc_metadata = CCPNCMetadata()
        if simulation.model_system:
            populate_computed_material_properties(
                ccpnc_metadata, simulation.model_system[0]
            )
        simulation.ccpnc_metadata = ccpnc_metadata

        # Create a shared upload-level ELN if no metadata file was found from any source
        if metadata_source is None:
            magres_files = sorted(find_all_files('*.magres', upload_root))
            linked_mainfiles = [
                os.path.relpath(path, upload_root) for path in magres_files
            ] or [self._get_mainfile_relative(archive)]
            metadata_reference = self.create_metadata_eln(
                archive=archive,
                logger=logger,
                linked_mainfiles=linked_mainfiles,
            )
            if metadata_reference:
                simulation.metadata_eln_reference = metadata_reference

    def parse(
        self,
        filepath: str,
        archive: 'EntryArchive',
        logger: 'BoundLogger',
        child_archives: dict[str, 'EntryArchive'] = None,
    ) -> None:
        self.mainfile = filepath
        self.maindir = os.path.dirname(self.mainfile)
        self.basename = os.path.basename(self.mainfile)
        self.archive = archive

        # Initialize the magres file parser (from parent class)
        self.init_parser(logger=logger)
        self._check_units_magres(logger=logger)

        # Create workflow
        archive.workflow2 = Workflow(name='CCPNC Magres Processing')

        # Adding Simulation to data
        simulation = Simulation()

        # Parse magres file structure and calculation parameters (from parent class)
        calculation_params = self.magres_file_parser.get('calculation', {})
        code = calculation_params.get('code', '')

        # If code is a list as in QE-GIPAW cases, join it into a string and update dict
        if isinstance(code, list):
            code = ' '.join(str(c) for c in code)
            calculation_params['code'] = code  # Update the dict with the fixed value

        # Validate supported codes
        supported_codes = ['CASTEP', 'QE']
        is_supported = any(supported in code for supported in supported_codes)

        if not is_supported:
            logger.error(
                f'Only CASTEP and QE-GIPAW based NMR simulations are '
                f'currently supported '
                f'by the CCPNC magres parser. Found calc_code: "{code}"'
            )
            return

        # Add XC functional mappings to calculation_params for the normalizer
        calculation_params['_xc_functional_type_map'] = self._xc_functional_type_map

        # Parse program information
        # Note: Older QE-GIPAW generated magres files may have limited metadata in the
        # calculation block, (e.g., calc_code_version='git'). The parser attempts to
        # extract version from calc_code field when necessary.
        program_name, program_version = self._parse_program_info(
            calculation_params, logger
        )
        simulation.program = Program(
            name=program_name,
            version=program_version,
        )
        # Parse model system (from parent class)
        model_system = self.parse_model_system(logger=logger)
        if model_system is not None:
            simulation.model_system.append(model_system)
            self._prepare_sample_and_sec_run(
                simulation, archive, logger, program_name, program_version
            )
        else:
            logger.error('Could not parse model system from magres file')

        # Parse model method (from parent class)
        model_method = self.parse_model_method(
            calculation_params=calculation_params, logger=logger
        )
        simulation.model_method.append(model_method)
        self._prepare_measurement_and_params(archive, calculation_params)

        # Parse NMR outputs with magnetic shielding
        outputs = self.parse_outputs_with_nmr_schema(
            simulation=simulation,
            logger=logger,
        )
        if outputs is not None:
            simulation.outputs.append(outputs)
        else:
            logger.error('Could not parse NMR outputs')

        self._parse_and_attach_metadata(simulation, calculation_params, archive, logger)

        archive.data = simulation

        # If a companion same-stem NMR <stem>.castep exists next to this .magres
        # file, merge its DFT provenance (SCF, energies, forces, k-points, cutoff,
        # XC functional, pseudopotentials) directly into this single entry.
        self._merge_companion_castep_provenance(simulation, archive, logger)

        # Link companion upstream workflows in the same upload (e.g. preceding
        # GeometryOptimization .castep or separate QE-GIPAW entry) when present.
        self.link_companion_workflows(logger=logger)

    @staticmethod
    def _merge_castep_method_settings(target_dft, source_dft, magres_sys) -> None:
        from nomad_simulations.schema_packages.basis_set import BasisSetContainer
        from nomad_simulations.schema_packages.numerical_settings import (
            KSpace,
            Pseudopotential,
        )

        if (
            getattr(target_dft, 'xc', None) is None
            and getattr(source_dft, 'xc', None) is not None
        ):
            target_dft.xc = source_dft.xc.m_copy(deep=True)
        if (
            getattr(target_dft, 'is_spin_polarized', None) is None
            and getattr(source_dft, 'is_spin_polarized', None) is not None
        ):
            target_dft.is_spin_polarized = source_dft.is_spin_polarized

        has_basis = any(
            isinstance(s, BasisSetContainer)
            for s in (target_dft.numerical_settings or [])
        )
        has_kspace = any(
            isinstance(s, KSpace) and s.k_mesh
            for s in (target_dft.numerical_settings or [])
        )
        target_states = (
            list(magres_sys.particle_states) if magres_sys is not None else []
        )
        for setting in source_dft.numerical_settings or []:
            if isinstance(setting, BasisSetContainer) and not has_basis:
                target_dft.numerical_settings.append(setting.m_copy(deep=True))
                has_basis = True
            elif isinstance(setting, KSpace) and not has_kspace:
                target_dft.numerical_settings.append(setting.m_copy(deep=True))
                has_kspace = True
            elif isinstance(setting, Pseudopotential):
                pp = Pseudopotential(name=setting.name)
                scope_syms = {
                    ps.chemical_symbol for ps in (setting.species_scope or [])
                }
                matched_states = [
                    ps for ps in target_states if ps.chemical_symbol in scope_syms
                ]
                if matched_states:
                    pp.species_scope = matched_states
                target_dft.numerical_settings.append(pp)

    @staticmethod
    def _merge_castep_outputs(target_out, source_out, force_perm=None) -> None:
        if source_out.scf_steps is not None and target_out.scf_steps is None:
            target_out.scf_steps = source_out.scf_steps.m_copy(deep=True)
        for attr in (
            'total_energies',
            'total_forces',
            'electronic_eigenvalues',
            'electronic_band_structures',
        ):
            src_items = getattr(source_out, attr, None) or []
            dst_list = getattr(target_out, attr, None)
            if not src_items or dst_list is None or len(dst_list) != 0:
                continue
            for item in src_items:
                if attr == 'total_forces':
                    # CASTEP order -> magres order; never attach scrambled forces.
                    if force_perm is None:
                        continue
                    copied = item.m_copy(deep=True)
                    copied.value = item.value[np.asarray(force_perm)]
                    dst_list.append(copied)
                else:
                    dst_list.append(item.m_copy(deep=True))

    @staticmethod
    def _companion_matches_entry(
        castep_sim: Simulation,
        simulation: Simulation,
        castep_path: str,
        logger: 'BoundLogger',
    ) -> bool:
        """Composition and periodic structure must both match before merging."""
        from collections import Counter

        magres_sys = simulation.model_system[0] if simulation.model_system else None
        castep_sys = castep_sim.model_system[0] if castep_sim.model_system else None
        if magres_sys is not None and castep_sys is not None:
            magres_syms = Counter(
                ps.chemical_symbol for ps in (magres_sys.particle_states or [])
            )
            castep_syms = Counter(
                ps.chemical_symbol for ps in (castep_sys.particle_states or [])
            )
            if magres_syms and castep_syms and magres_syms != castep_syms:
                logger.warning(
                    f'Skipping companion {castep_path}: composition mismatch '
                    f'({dict(castep_syms)} vs {dict(magres_syms)})'
                )
                return False

        if not structures_match(castep_sim, 0, simulation, 0):
            logger.warning(
                f'Skipping companion {castep_path}: structure does not match '
                'the magres entry (different cell or atomic positions)'
            )
            return False
        return True

    def _merge_companion_castep_provenance(
        self,
        simulation: Simulation,
        archive: 'EntryArchive',
        logger: 'BoundLogger',
    ) -> bool:
        """Merge DFT provenance from a same-stem NMR `<stem>.castep` file into
        `simulation` so a single CASTEP NMR run produces one unified NOMAD entry."""
        stem, _ = os.path.splitext(self.mainfile)
        castep_path = f'{stem}.castep'
        if os.path.islink(castep_path):
            logger.warning(f'Ignoring symlinked companion CASTEP file {castep_path}')
            return False
        if not os.path.isfile(castep_path):
            return False

        try:
            from nomad_simulation_parsers.parsers.castep.castep_file_parser import (
                parse_castep_nmr_provenance,
            )

            parsed = parse_castep_nmr_provenance(castep_path, logger=logger)
        except Exception as exc:
            logger.warning(
                f'Failed to merge companion CASTEP file {castep_path}: {exc}'
            )
            return False

        if parsed is None or not parsed[2]:
            return False

        castep_sim, castep_wf, _ = parsed

        if not self._companion_matches_entry(
            castep_sim, simulation, castep_path, logger
        ):
            return False

        magres_sys = simulation.model_system[0] if simulation.model_system else None
        castep_sys = castep_sim.model_system[0] if castep_sim.model_system else None
        force_perm = align_atom_indices(castep_sim, 0, simulation, 0)
        if force_perm is None:
            logger.warning(
                f'Could not align atoms of companion {castep_path} with the magres '
                'entry; total forces will not be merged'
            )
        if magres_sys is not None and castep_sys is not None:
            _copy_missing_masses(magres_sys, castep_sys)

        if (
            simulation.program is not None
            and not simulation.program.version
            and castep_sim.program is not None
            and castep_sim.program.version
        ):
            simulation.program.version = castep_sim.program.version

        if simulation.model_method and castep_sim.model_method:
            self._merge_castep_method_settings(
                simulation.model_method[0], castep_sim.model_method[0], magres_sys
            )

        if simulation.outputs and castep_sim.outputs:
            self._merge_castep_outputs(
                simulation.outputs[0], castep_sim.outputs[0], force_perm
            )

        if castep_wf is not None:
            archive.workflow2 = castep_wf.m_copy(deep=True)

        logger.info(f'Merged companion CASTEP NMR provenance from {castep_path}')
        return True
