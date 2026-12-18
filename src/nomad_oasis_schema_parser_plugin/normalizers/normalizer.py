import json
from typing import TYPE_CHECKING

from nomad import atomutils
from nomad.atomutils import Formula
from nomad.datamodel import EntryArchive
from nomad.datamodel.results import (
    Properties,
    Relation,
    Results,
    SpectroscopicProperties,
    System,
)
from nomad.datamodel.results import Simulation as OldModelSimulation
from nomad.normalizing import Normalizer
from nomad.normalizing.common import (
    ase_atoms_from_nomad_atoms,
    cell_from_ase_atoms,
)
from nomad.normalizing.results import ResultsNormalizer
from nomad.utils import get_logger

if TYPE_CHECKING:
    pass


from nomad_oasis_schema_parser_plugin.schema_packages.metadata_sync_utilities import (
    create_ccpnc_metadata_from_dict,
    eln_dict_to_metadata_dict,
    populate_computed_material_properties,
)
from nomad_oasis_schema_parser_plugin.schema_packages.schema_package import (
    CCPNCMetadata,
    CCPNCSimulation,
)


class CCPNCNormalizer(Normalizer):
    """Normalizer for the CCPNC custom parser."""

    normalizer_level = 3

    def normalize(
        self,
        archive: EntryArchive,
        logger=None,
    ) -> None:
        if logger is None:
            logger = get_logger(__name__)
        self.logger = logger.bind(normalizer=self.__class__.__name__)

        if not isinstance(archive.data, CCPNCSimulation) and not hasattr(
            archive, '_ccpnc_sample'
        ):
            return

        # Create normalizer instance
        results_normalizer = ResultsNormalizer()
        results_normalizer.entry_archive = archive
        results_normalizer.logger = self.logger

        if hasattr(archive, '_ccpnc_sample') and hasattr(archive, '_ccpnc_measurement'):
            # Normalize measurement using the results normalizer
            results_normalizer.normalize_measurement(archive._ccpnc_measurement)

            # Populate topology using the run section atoms reference
            if hasattr(archive, '_ccpnc_sec_run'):
                self._populate_topology(
                    archive, archive._ccpnc_sec_run.system[0].atoms, logger=self.logger
                )

        # List of fields to check and populate from topology[0] if missing or empty
        fields = [
            'elements',
            'chemical_formula_descriptive',
            'chemical_formula_reduced',
            'chemical_formula_hill',
            'chemical_formula_iupac',
            'chemical_formula_anonymous',
        ]
        if (
            hasattr(archive, 'results')
            and hasattr(archive.results, 'material')
            and hasattr(archive.results.material, 'topology')
            and archive.results.material.topology
        ):
            topo_buffer = archive.results.material.topology[0]
            for field in fields:
                value = getattr(archive.results.material, field, None)
                topo_value = getattr(topo_buffer, field, None)
                if not value and topo_value:
                    setattr(archive.results.material, field, topo_value)

        # Populate nested per-site NMR search records under
        # results.properties.spectroscopic.nmr_sites
        self._populate_nmr_sites(archive, logger)

        # Clear the 'unavailable' fallback set by DFT.normalize() when no XC functional
        # is present in the magres file. Prefer unpopulated over a misleading default.
        for mm in getattr(archive.data, 'model_method', None) or []:
            if getattr(mm, 'jacobs_ladder', None) == 'unavailable':
                mm.jacobs_ladder = None

        # Synchronize user-entered metadata from ELN if present, and always ensure
        # computable material properties (formula, stoichiometry, elements_ratios)
        # are populated from model_system.
        self._synchronize_metadata_from_eln(archive, logger)
        model_systems = getattr(archive.data, 'model_system', None) or []
        if model_systems:
            if getattr(archive.data, 'ccpnc_metadata', None) is None:
                archive.data.ccpnc_metadata = CCPNCMetadata()
            populate_computed_material_properties(
                archive.data.ccpnc_metadata, model_systems[0]
            )

        # Best-effort sync of user-chosen CCP-NC license to NOMAD's native
        # archive.metadata.license (Issue 04).
        self._sync_license_to_metadata(archive)

    def _sync_license_to_metadata(self, archive: EntryArchive) -> None:
        ccpnc_record = getattr(
            getattr(archive.data, 'ccpnc_metadata', None), 'ccpnc_record', None
        )
        chosen_license = getattr(ccpnc_record, 'license', None)
        if chosen_license and getattr(archive, 'metadata', None) is not None:
            try:
                archive.metadata.license = chosen_license
            except Exception as exc:
                self.logger.debug(
                    f'Could not sync license to archive.metadata.license: {exc}'
                )

    _MIN_CELL_VOLUME = 1e-6
    _MS_EIGVAL_SPLIT_TOL_PPM = 0.1
    _EFG_EIGVAL_SPLIT_TOL_AU = 1e-3
    _MS_EIGVAL_WARN_TOL_PPM = 0.01
    _EFG_EIGVAL_WARN_TOL_AU = 1e-4

    @staticmethod
    def _symmetric_eigenvalues(
        tensor_obj, unit: str
    ) -> tuple[float, float, float] | None:
        """Return ascending sorted eigenvalues of the symmetric part of a 3x3
        NMR tensor (`value` quantity converted to `unit`), or None if absent."""
        if tensor_obj is None:
            return None
        raw = getattr(tensor_obj, 'value', None)
        if raw is None:
            return None
        import numpy as np

        try:
            if hasattr(raw, 'to'):
                arr = np.asarray(raw.to(unit).magnitude, dtype=float)
            elif hasattr(raw, 'magnitude'):
                arr = np.asarray(raw.magnitude, dtype=float)
            else:
                arr = np.asarray(raw, dtype=float)
        except Exception:
            return None
        if arr.shape != (3, 3) or not np.all(np.isfinite(arr)):
            return None
        sym = 0.5 * (arr + arr.T)
        vals = np.linalg.eigvalsh(sym)
        return (float(vals[0]), float(vals[1]), float(vals[2]))

    @staticmethod
    def _to_magnitude(val, unit: str | None = None) -> float | None:
        """Convert a pint Quantity or numeric value to a plain float
        (in `unit` if given)."""
        if val is None:
            return None
        if hasattr(val, 'to') and unit is not None:
            try:
                return float(val.to(unit).magnitude)
            except Exception:
                pass
        if hasattr(val, 'magnitude'):
            return float(val.magnitude)
        return float(val)

    @staticmethod
    def _get_equivalent_atom_ids(model_system, logger=None) -> list[int] | None:
        """Return crystallographic equivalent-atom group IDs from spglib, or None
        if symmetry analysis is not applicable (e.g. non-periodic or missing cell)."""
        try:
            import numpy as np
            import spglib
            from ase.data import atomic_numbers

            positions = getattr(model_system, 'positions', None)
            lattice = getattr(model_system, 'lattice_vectors', None)
            pbc = getattr(model_system, 'periodic_boundary_conditions', None)
            particle_states = getattr(model_system, 'particle_states', None)
            if (
                positions is None
                or lattice is None
                or not particle_states
                or (pbc is not None and not any(pbc))
            ):
                return None

            pos_ang = np.asarray(
                positions.to('angstrom').magnitude
                if hasattr(positions, 'to')
                else positions,
                dtype=float,
            )
            cell_ang = np.asarray(
                lattice.to('angstrom').magnitude
                if hasattr(lattice, 'to')
                else lattice,
                dtype=float,
            )
            if (
                cell_ang.shape != (3, 3)
                or abs(np.linalg.det(cell_ang)) < CCPNCNormalizer._MIN_CELL_VOLUME
            ):
                return None

            numbers = [
                atomic_numbers.get(getattr(a, 'chemical_symbol', ''), 0)
                for a in particle_states
            ]
            if any(z == 0 for z in numbers) or len(numbers) != len(pos_ang):
                return None

            scaled_pos = np.linalg.solve(cell_ang.T, pos_ang.T).T
            dataset = spglib.get_symmetry_dataset(
                (cell_ang, scaled_pos, numbers), symprec=1e-2
            )
            if dataset is None:
                return None
            equiv = (
                dataset.equivalent_atoms
                if hasattr(dataset, 'equivalent_atoms')
                else dataset['equivalent_atoms']
            )
            return [int(x) for x in equiv]
        except Exception as exc:
            if logger is not None:
                logger.debug(f'Skipping NMR site symmetry deduplication: {exc}')
            return None

    @staticmethod
    def _eigenvalues_match(
        e1: tuple[float, float, float] | None,
        e2: tuple[float, float, float] | None,
        tol: float,
    ) -> bool:
        if (e1 is None) != (e2 is None):
            return False
        if e1 is None or e2 is None:
            return True
        return max(abs(a - b) for a, b in zip(e1, e2)) <= tol

    @classmethod
    def _sites_nmr_equivalent(
        cls,
        s1,
        s2,
        eig1: tuple[
            tuple[float, float, float] | None, tuple[float, float, float] | None
        ]
        | None = None,
        eig2: tuple[
            tuple[float, float, float] | None, tuple[float, float, float] | None
        ]
        | None = None,
    ) -> bool:
        """Check whether two `NMRSite` records agree in element, chemical_group,
        atom_types, NMR tensor invariants, and full symmetric MS/EFG eigenvalues
        within tight numerical tolerances."""
        metadata_matches = (
            s1.element == s2.element
            and s1.chemical_group == s2.chemical_group
            and sorted(s1.atom_types or []) == sorted(s2.atom_types or [])
        )
        if not metadata_matches:
            return False

        checks = (
            ('magnetic_shielding_isotropy', 'ppm', 0.05),
            ('magnetic_shielding_span', 'ppm', 0.1),
            ('efg_vzz', 'a_u_efg', 1e-3),
            ('efg_asymmetry', None, 1e-2),
        )
        for attr, unit, tol in checks:
            v1 = cls._to_magnitude(getattr(s1, attr, None), unit)
            v2 = cls._to_magnitude(getattr(s2, attr, None), unit)
            if (v1 is None) != (v2 is None):
                return False
            if v1 is not None and v2 is not None and abs(v1 - v2) > tol:
                return False

        if eig1 is None or eig2 is None:
            return True
        return cls._eigenvalues_match(
            eig1[0], eig2[0], cls._MS_EIGVAL_SPLIT_TOL_PPM
        ) and cls._eigenvalues_match(
            eig1[1], eig2[1], cls._EFG_EIGVAL_SPLIT_TOL_AU
        )

    @classmethod
    def _build_nmr_site(cls, atom, atom_index: int, ms, efg, existing_atom_types):
        """Build one `NMRSite` record merging MS, EFG, default Cq,
        and any atom_types."""
        from nomad.units import ureg

        from nomad_oasis_schema_parser_plugin.normalizers.nmr_isotopes import (
            compute_default_cq_mhz,
        )
        from nomad_oasis_schema_parser_plugin.schema_packages.schema_package import (
            NMRSite,
        )

        chemical_symbol = getattr(atom, 'chemical_symbol', None)
        if chemical_symbol is None:
            return None

        site = NMRSite()
        site.element = chemical_symbol
        site.site_label = getattr(atom, 'label', None)
        site.atom_index = atom_index
        site.equivalent_atom_indices = [atom_index]
        site.multiplicity = 1
        by_index, by_label = existing_atom_types
        prev_typing = by_index.get(atom_index)
        if prev_typing is None and site.site_label:
            prev_typing = by_label.get(site.site_label)
        if prev_typing is not None:
            prev_group, prev_types = prev_typing
            if prev_group:
                site.chemical_group = prev_group
            if prev_types:
                site.atom_types = prev_types

        if ms is not None:
            site.magnetic_shielding_isotropy = getattr(ms, 'isotropy', None)
            site.magnetic_shielding_anisotropy = getattr(ms, 'anisotropy', None)
            site.magnetic_shielding_reduced_anisotropy = getattr(
                ms, 'reduced_anisotropy', None
            )
            site.magnetic_shielding_asymmetry = getattr(ms, 'asymmetry', None)
            site.magnetic_shielding_span = getattr(ms, 'span', None)
            site.magnetic_shielding_skew = getattr(ms, 'skew', None)

        if efg is not None:
            vzz = getattr(efg, 'Vzz', None)
            site.efg_vzz = vzz
            site.efg_asymmetry = getattr(efg, 'asymmetry', None)
            vzz_au = cls._to_magnitude(vzz, 'a_u_efg')
            cq_result = compute_default_cq_mhz(chemical_symbol, vzz_au)
            if cq_result is not None:
                cq_mhz, iso_label = cq_result
                site.efg_cq = cq_mhz * ureg('MHz')
                site.efg_cq_isotope = iso_label

        return site

    @staticmethod
    def _get_existing_atom_types(
        archive: EntryArchive,
    ) -> tuple[
        dict[int, tuple[str | None, list[str]]],
        dict[str, tuple[str | None, list[str]]],
    ]:
        """Collect any chemical_group and atom_types already populated on
        existing nmr_sites, keyed by every atom index in equivalent_atom_indices
        (and by site_label as fallback) so symmetry-equivalent sites are never
        split on re-normalization."""
        by_index: dict[int, tuple[str | None, list[str]]] = {}
        by_label: dict[str, tuple[str | None, list[str]]] = {}
        spectroscopic = getattr(
            getattr(archive.results, 'properties', None), 'spectroscopic', None
        )
        for prev in getattr(spectroscopic, 'nmr_sites', None) or []:
            if not (prev.chemical_group or prev.atom_types):
                continue
            payload = (prev.chemical_group, list(prev.atom_types or []))
            raw_indices = getattr(prev, 'equivalent_atom_indices', None)
            if raw_indices is not None and len(raw_indices) > 0:
                indices = [int(i) for i in raw_indices]
            elif getattr(prev, 'atom_index', None) is not None:
                indices = [int(prev.atom_index)]
            else:
                indices = []
            for idx in indices:
                by_index[idx] = payload
            if prev.site_label:
                by_label[prev.site_label] = payload
        return by_index, by_label

    @classmethod
    def _group_equivalent_sites(cls, raw_sites, logger=None):
        """Group sites by crystallographic equivalence class, sub-splitting
        whenever NMR tensors (invariants or symmetric eigenvalues) differ."""
        grouped_by_eq: dict[int, list[list[tuple[int, object, tuple | None]]]] = {}
        for item in raw_sites:
            idx, eq_id, site = item[0], item[1], item[2]
            eigs = item[3] if len(item) > 3 else None  # noqa: PLR2004
            clusters = grouped_by_eq.setdefault(eq_id, [])
            placed = False
            for cluster in clusters:
                if cls._sites_nmr_equivalent(cluster[0][1], site, cluster[0][2], eigs):
                    cluster.append((idx, site, eigs))
                    placed = True
                    break
            if not placed:
                clusters.append([(idx, site, eigs)])

        nmr_sites = []
        for clusters in grouped_by_eq.values():
            if len(clusters) > 1 and logger is not None:
                labels = [
                    getattr(c[0][1], 'site_label', None) or f'atom {c[0][0]}'
                    for c in clusters
                ]
                logger.warning(
                    'Symmetry-equivalent atoms sub-split by NMR tensor differences: '
                    f'{labels}'
                )
            for cluster in clusters:
                rep_idx, rep_site, _ = cluster[0]
                indices = [i for i, _, _ in cluster]
                rep_site.atom_index = rep_idx
                rep_site.equivalent_atom_indices = indices
                rep_site.multiplicity = len(indices)

                if len(cluster) > 1 and logger is not None:
                    ms_eigs = [e[0] for _, _, e in cluster if e and e[0] is not None]
                    efg_eigs = [e[1] for _, _, e in cluster if e and e[1] is not None]
                    ms_spread = (
                        max(
                            max(v[k] for v in ms_eigs) - min(v[k] for v in ms_eigs)
                            for k in range(3)
                        )
                        if len(ms_eigs) > 1
                        else 0.0
                    )
                    efg_spread = (
                        max(
                            max(v[k] for v in efg_eigs) - min(v[k] for v in efg_eigs)
                            for k in range(3)
                        )
                        if len(efg_eigs) > 1
                        else 0.0
                    )
                    if (
                        ms_spread > cls._MS_EIGVAL_WARN_TOL_PPM
                        or efg_spread > cls._EFG_EIGVAL_WARN_TOL_AU
                    ):
                        label = (
                            getattr(rep_site, 'site_label', None) or f'atom {rep_idx}'
                        )
                        logger.warning(
                            f'Equivalent NMR site {label} (multiplicity '
                            f'{len(indices)}) shows tensor eigenvalue spread: '
                            f'MS={ms_spread:.4f} ppm, EFG={efg_spread:.5f} a.u.'
                        )

                nmr_sites.append(rep_site)
        return nmr_sites

    @staticmethod
    def _ensure_spectroscopic(archive: EntryArchive):
        if archive.results is None:
            archive.results = Results()
        if archive.results.properties is None:
            archive.results.properties = Properties()
        if archive.results.properties.spectroscopic is None:
            archive.results.properties.spectroscopic = SpectroscopicProperties()
        return archive.results.properties.spectroscopic

    def _populate_nmr_sites(self, archive: EntryArchive, logger) -> None:
        """Populate `results.properties.spectroscopic.nmr_sites` with one nested
        `NMRSite` record per symmetry- and NMR-inequivalent atomic site combining
        magnetic shielding, EFG invariants, default-isotope Cq, and multiplicity."""
        outputs = getattr(archive.data, 'outputs', None) or []
        model_systems = getattr(archive.data, 'model_system', None) or []
        if not outputs or not model_systems:
            logger.info('Missing outputs or model_system for NMR site population.')
            return

        particle_states = getattr(model_systems[0], 'particle_states', None)
        if not particle_states:
            logger.warning('No particle_states found in model_system.')
            return

        ms_list = getattr(outputs[0], 'magnetic_shieldings', None) or []
        efg_list = getattr(outputs[0], 'electric_field_gradients', None) or []
        if not ms_list and not efg_list:
            logger.info('No magnetic_shieldings or electric_field_gradients found.')
            return

        for tensor_obj in (*ms_list, *efg_list):
            if hasattr(tensor_obj, 'normalize') and not hasattr(
                tensor_obj, '_normalized'
            ):
                tensor_obj.normalize(archive, logger)
                tensor_obj._normalized = True

        ms_by_atom = {
            id(ms.entity_ref): ms
            for ms in ms_list
            if getattr(ms, 'entity_ref', None) is not None
        }
        efg_by_atom = {
            id(efg.entity_ref): efg
            for efg in efg_list
            if getattr(efg, 'entity_ref', None) is not None
        }

        existing_atom_types = self._get_existing_atom_types(archive)
        equiv_ids = self._get_equivalent_atom_ids(model_systems[0], logger=logger)

        raw_sites = []
        for idx, atom in enumerate(particle_states):
            ms = ms_by_atom.get(id(atom))
            efg = efg_by_atom.get(id(atom))
            if ms is None and efg is None:
                continue
            site = self._build_nmr_site(atom, idx, ms, efg, existing_atom_types)
            if site is not None:
                eq_id = equiv_ids[idx] if equiv_ids is not None else idx
                eigs = (
                    self._symmetric_eigenvalues(ms, 'ppm'),
                    self._symmetric_eigenvalues(efg, 'a_u_efg'),
                )
                raw_sites.append((idx, eq_id, site, eigs))

        if not raw_sites:
            logger.warning('No valid NMR site records to populate.')
            return

        nmr_sites = self._group_equivalent_sites(raw_sites, logger=logger)

        # Roll up unique chemical groups from already-tagged nmr_sites (and clear
        # any stale values if tags were removed). External atom-typing normalizers
        # running after CCPNCNormalizer (normalizer_level >= 4) should also update
        # results.properties.spectroscopic.chemical_groups on the initial pass.
        spectroscopic = self._ensure_spectroscopic(archive)
        spectroscopic.nmr_sites = nmr_sites
        unique_groups = sorted(
            {s.chemical_group for s in nmr_sites if getattr(s, 'chemical_group', None)}
        )
        spectroscopic.chemical_groups = unique_groups or None
        logger.info(
            f'Successfully populated results.properties.spectroscopic.nmr_sites '
            f'with {len(nmr_sites)} unique sites (from {len(raw_sites)} atoms).'
        )

    def _analyze_symmetry(self, ase_atoms, logger=None):
        """Run MatID symmetry analysis on an ASE Atoms object.

        Returns a populated SymmetryNew section, or None if analysis fails.
        """
        try:
            from matid import SymmetryAnalyzer
            from nomad.datamodel.results import SymmetryNew
            from nomad.normalizing.common import wyckoff_sets_from_matid

            symm_analyzer = SymmetryAnalyzer(ase_atoms, 1e-2)  # 0.01 Å tolerance

            symmetry_section = SymmetryNew()
            symmetry_section.symmetry_method = 'MatID'
            symmetry_section.space_group_number = (
                symm_analyzer.get_space_group_number()
            )
            symmetry_section.space_group_symbol = (
                symm_analyzer.get_space_group_international_short()
            )
            symmetry_section.hall_number = symm_analyzer.get_hall_number()
            symmetry_section.hall_symbol = symm_analyzer.get_hall_symbol()
            symmetry_section.point_group = symm_analyzer.get_point_group()
            symmetry_section.crystal_system = symm_analyzer.get_crystal_system()
            symmetry_section.bravais_lattice = symm_analyzer.get_bravais_lattice()

            try:
                symmetry_section.origin_shift = (
                    symm_analyzer._get_spglib_origin_shift()
                )
                symmetry_section.transformation_matrix = (
                    symm_analyzer._get_spglib_transformation_matrix()
                )
            except Exception:
                pass  # These may not always be available

            try:
                wyckoff_sets = symm_analyzer.get_wyckoff_sets_conventional()
                if wyckoff_sets:
                    symmetry_section.wyckoff_sets = wyckoff_sets_from_matid(
                        wyckoff_sets
                    )
            except Exception:
                pass

            try:
                spg_number = symm_analyzer.get_space_group_number()
                conv_system = symm_analyzer.get_conventional_system()
                atom_species = conv_system.get_atomic_numbers()
                wyckoffs = symm_analyzer.get_wyckoff_letters_conventional()
                norm_wyckoff = atomutils.get_normalized_wyckoff(
                    atom_species, wyckoffs
                )
                proto_dict = atomutils.search_aflow_prototype(
                    spg_number, norm_wyckoff
                )
                if proto_dict:
                    symmetry_section.prototype_label_aflow = proto_dict.get(
                        'aflow_prototype_id'
                    )
                    from nomad.datamodel.results import structure_name_map
                    symmetry_section.prototype_name = structure_name_map.get(
                        proto_dict.get('Notes')
                    )
            except Exception:
                pass

            logger.info(
                f'Successfully created symmetry analysis: '
                f'space group {symmetry_section.space_group_number}'
            )
            return symmetry_section

        except Exception as e:
            logger.warning(f'Could not perform symmetry analysis: {e}')
            return None

    def _get_dimensionality(self, archive, logger=None):
        """Determine dimensionality from model_system PBC and lattice vectors."""
        try:
            if (
                hasattr(archive.data, 'model_system')
                and len(archive.data.model_system) > 0
            ):
                model_sys = archive.data.model_system[0]
                pbc = getattr(
                    model_sys,
                    'periodic_boundary_conditions',
                    [False, False, False],
                )
                lattice = getattr(model_sys, 'lattice_vectors', None)
                if lattice is not None and pbc:
                    return f'{sum(pbc)}D'
                return '3D'  # Default assumption for bulk systems
            return '3D'  # Default fallback
        except Exception as e:
            logger.warning(f'Could not determine dimensionality: {e}')
            return '3D'  # Safe default

    def _populate_topology(
        self, archive: EntryArchive, atoms_data, logger=None
    ) -> None:
        """Populate the topology section with atoms_ref and cell information."""

        # Check if topology already exists
        existing_topology = archive.m_xpath('results.material.topology')
        if existing_topology:
            self.logger.info('Topology already exists, skipping population')
            return

        try:
            # Get masses if available
            masses = atomutils.get_masses_from_computational_model(
                archive, repr_system=None
            )

            # Create the topology list
            topology: list[System] = []

            # Create ASE compatible Atoms object from atoms_data
            ase_atoms = ase_atoms_from_nomad_atoms(atoms_data)

            # Extract composition data from atoms
            elements = list(set(ase_atoms.get_chemical_symbols()))
            n_atoms = len(ase_atoms)

            # Create chemical formula object using NOMAD's Formula utility
            formula_obj = Formula(ase_atoms.get_chemical_formula())

            symmetry_section = self._analyze_symmetry(ase_atoms, logger)
            dimensionality = self._get_dimensionality(archive, logger)

            # Create the original/root system with composition data
            original_system = System(
                method='parser',
                label='original',
                description='A representative system from the CCPNC calculation.',
                system_relation=Relation(type='root'),
                atoms_ref=atoms_data,
                dimensionality=dimensionality,
                # Add composition information
                elements=elements,
                chemical_formula_hill=formula_obj.format('hill'),
                chemical_formula_reduced=formula_obj.format('reduced'),
                chemical_formula_iupac=formula_obj.format('iupac'),
                chemical_formula_descriptive=formula_obj.format('descriptive'),
                chemical_formula_anonymous=formula_obj.format('anonymous'),
                n_atoms=n_atoms,
            )

            # Update cell information for structure viewer
            original_system.cell = cell_from_ase_atoms(
                ase_atoms,
                masses=masses,
                atom_labels=getattr(atoms_data, 'labels', None),
            )
            index = len(topology)
            original_system.system_id = f'results/material/topology/{index}'
            if symmetry_section is not None:
                original_system.symmetry = symmetry_section
            topology.append(original_system)
            archive.results.material.topology = topology

            archive.results.material.dimensionality = dimensionality

            # Set elemental composition from formula
            if not archive.results.material.elemental_composition:
                try:
                    archive.results.material.elemental_composition = (
                        formula_obj.elemental_composition()
                    )
                except Exception as e:
                    logger.warning(f'Could not set elemental_composition: {e}')

        except Exception as e:
            self.logger.error('Failed to populate topology', exc_info=e, error=str(e))

    def _populate_simulation_dft(
        self, archive: EntryArchive, calculation_params: dict
    ) -> None:
        """Populate the simulation.dft section with CCPNC-specific data."""

        # Ensure results.method exists
        if not hasattr(archive, 'results') or not archive.results:
            self.logger.warning(
                'No results section found, cannot populate simulation.dft'
            )
            return

        if not hasattr(archive.results, 'method') or not archive.results.method:
            self.logger.warning(
                'No method section found, cannot populate simulation.dft'
            )
            return

        method = archive.results.method
        # Create simulation section
        if not hasattr(method, 'simulation') or not method.simulation:
            method.simulation = OldModelSimulation()
            self.logger.info('Created new simulation section')
        else:
            self.logger.info('Using existing simulation section')

        # Get program information and populate simulation section
        program_name = 'Unknown'
        program_version = 'Unknown'
        if (
            hasattr(archive, 'run')
            and archive.run
            and hasattr(archive.run[0], 'program')
        ):
            run_program = archive.run[0].program
            program_name = getattr(run_program, 'name', 'Unknown')
            program_version = getattr(run_program, 'version', 'Unknown')

        # Set program name and version
        method.simulation.program_name = program_name
        method.simulation.program_version = program_version

    def _synchronize_metadata_from_eln(
        self, archive: EntryArchive, logger=None
    ) -> bool:
        """
        Synchronize metadata from an associated ELN archive using the single
        consolidated `eln_dict_to_metadata_dict` + `create_ccpnc_metadata_from_dict`
        pipeline. Checks per-entry `<stem>_metadata.archive.json` before shared
        `metadata.archive.json`.
        """
        if (
            not hasattr(archive.data, 'metadata_eln_reference')
            or archive.data.metadata_eln_reference is None
        ):
            return False

        if not hasattr(archive.m_context, 'raw_file'):
            return False

        import os

        mainfile = getattr(getattr(archive, 'metadata', None), 'mainfile', None) or ''
        stem = os.path.splitext(mainfile)[0] if mainfile else ''
        candidate_files = []
        if stem:
            candidate_files.append(f'{stem}_metadata.archive.json')
        if mainfile and os.path.dirname(mainfile):
            candidate_files.append(
                os.path.join(os.path.dirname(mainfile), 'metadata.archive.json')
            )
        candidate_files.append('metadata.archive.json')

        eln_data = None
        for metadata_file in candidate_files:
            try:
                with archive.m_context.raw_file(metadata_file, 'r') as f:
                    metadata_data = json.load(f)
                candidate_data = metadata_data.get('data', {})
                if isinstance(candidate_data, dict) and candidate_data:
                    eln_data = candidate_data
                    break
            except (FileNotFoundError, KeyError):
                continue
            except Exception as e:
                self.logger.error(f'Error reading ELN {metadata_file}: {e}')
                return False

        if not eln_data:
            return False

        relevant_fields = (
            'chemical_name',
            'orcid_id',
            'license',
            'doi',
            'external_database_name',
            'external_database_name_other',
            'external_database_reference_code',
            'structural_descriptor_notes',
            'uploader_author_notes',
        )
        if not any(eln_data.get(field) for field in relevant_fields):
            return False

        metadata_dict = eln_dict_to_metadata_dict(eln_data)
        synced = create_ccpnc_metadata_from_dict(
            metadata_dict,
            getattr(archive, '_ccpnc_calculation_params', None) or {},
            logger or self.logger,
        )
        model_systems = getattr(archive.data, 'model_system', None) or []
        if model_systems:
            populate_computed_material_properties(synced, model_systems[0])

        archive.data.ccpnc_metadata = synced
        self.logger.info('Successfully synchronized metadata from ELN')
        return True
