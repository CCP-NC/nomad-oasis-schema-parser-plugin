from typing import (
    TYPE_CHECKING,
)

if TYPE_CHECKING:
    pass

import numpy as np
from nomad.config import config
from nomad.datamodel.data import ArchiveSection
from nomad.datamodel.results import (
    SpectroscopicProperties as BaseSpectroscopicProperties,
)
from nomad.metainfo import (
    JSON,
    MSection,
    Quantity,
    Reference,
    SchemaPackage,
    Section,
    SubSection,
)
from nomad.metainfo.elasticsearch_extension import Elasticsearch
from nomad_simulations.schema_packages.general import Simulation
from nomad_simulations.schema_packages.model_method import DFT

from nomad_oasis_schema_parser_plugin.schema_packages.eln_metadata import (
    CCPNCMetadataELN,
)

configuration = config.get_plugin_entry_point(
    'nomad_oasis_schema_parser_plugin.schema_packages:ccpnc_schema_entry_point'
)

m_package = SchemaPackage()


class MaterialProperties(ArchiveSection):
    chemical_name = Quantity(
        type=str,
        description="""
        Free-text chemical name assigned by users. Each distinct name
        (including differences in case or formatting) appears as its own
        checkbox option below — near-duplicate names are not merged.
        """,
    )

    chemical_name_tokens = Quantity(
        type=str,
        shape=['*'],
        description="""
        Free-text chemical name, but tokenised to take individual words in the name to
        assist in wildcard searches.
        """,
    )

    formula = Quantity(
        # type=[(str, int)],  # better to use JSON type
        type=JSON,
        shape=['*'],
        description="""
        Dictionary containing the species (chemical symbol of an element in the 
        material) as keys and number of atoms of that element in the material as their 
        value.
        """,
    )

    stoichiometry = Quantity(
        type=JSON,
        shape=['*'],
        description="""
        Reduced proportion of materials details.
        """,
    )

    elements_ratios = Quantity(
        type=np.float64,
        shape=['*'],
        description="""
        Ratio of constituent elements (each element is a number between 0 and 1).
        """,
    )


class PublicationRecord(ArchiveSection):
    doi = Quantity(
        type=str,
        description="""
        Digital Object Identifier if results are part of a publication.
        """,
    )


class ORCID(ArchiveSection):
    orcid_id = Quantity(
        type=str,
        description="""
        Dictionary containing the ORCID IDs of the author (keys) and uploader (values) 
        profiles.
        """,
    )


class CCPNCRecord(ArchiveSection):
    visible = Quantity(
        type=bool,
        description="""
        A boolean value that indicates if the record is to be hidden or available to be 
        returned when searched.
        """,
    )

    immutable_id = Quantity(
        type=str,
        description="""
        7-digit unique record identifier, zero-padded on the left. To search
        for a specific record, enter all 7 digits, e.g. record 1 must be
        entered as '0000001', not '1'. Search requires an exact match.
        """,
    )

    license = Quantity(
        type=str,
        description="""
        License under which the record is released.
        """,
    )


class ExternalDatabaseReference(ArchiveSection):
    external_database_name = Quantity(
        type=str,
        description="""
        External database where additional information on the material exists.
        Permitted values, shown as checkboxes below: 'csd' (Cambridge
        Structural Database), 'icsd' (Inorganic Crystal Structure Database),
        'cod' (Crystallography Open Database), 'other', or 'n/a'.
        """,
    )

    external_database_name_other = Quantity(
        type=str,
        description="""
        External database name where additional information on the material exists.
        Use this field if 'other' is selected in the 'external_database_name' field.
        """,
    )

    external_database_reference_code = Quantity(
        type=str,
        description="""
        Specific database code pointing to the material or a polymorphic form of the 
        material.
        """,
    )


class FreeTextMetadata(ArchiveSection):
    uploader_author_notes = Quantity(
        type=str,
        description="""
        Additional metadata that authors want to indicate about the computation.
        """,
    )

    structural_descriptor_notes = Quantity(
        type=str,
        description="""
        Additional notes specific to the polymorphic forms of the material.
        """,
    )


class CCPNCMetadata(ArchiveSection):
    material_properties = SubSection(section_def=MaterialProperties)
    orcid = SubSection(section_def=ORCID)
    ccpnc_record = SubSection(section_def=CCPNCRecord)
    external_database_reference = SubSection(section_def=ExternalDatabaseReference)
    free_text_metadata = SubSection(section_def=FreeTextMetadata)
    publication_record = SubSection(section_def=PublicationRecord)

_SITE_LABEL_DESCRIPTION = (
    "Atomic site label as it appears in the source magres file, e.g. 'H_1'."
)


class NMRSite(MSection):
    """Per-site NMR tensor summary indexed as an Elasticsearch nested object
    under `results.properties.spectroscopic.nmr_sites` for correlated site search."""

    m_def = Section(
        label_quantity='site_label',
        description=(
            'Per-site NMR magnetic shielding, electric field gradient invariants, '
            'and chemical-environment tags.'
        ),
    )

    element = Quantity(
        type=str,
        description="Chemical element symbol of the atomic site, e.g. 'H', 'C', 'O'.",
        a_elasticsearch=Elasticsearch(),
    )
    site_label = Quantity(
        type=str,
        description=_SITE_LABEL_DESCRIPTION,
        a_elasticsearch=Elasticsearch(),
    )
    atom_index = Quantity(
        type=np.int32,
        description=(
            '0-based index of the representative atom in '
            'model_system[0].particle_states '
            '(used for highlighting matched sites in 3D viewers).'
        ),
        a_elasticsearch=Elasticsearch(),
    )
    equivalent_atom_indices = Quantity(
        type=np.int32,
        shape=['*'],
        description=(
            'All 0-based atom indices in model_system[0].particle_states that are '
            'symmetry- and NMR-equivalent to this site.'
        ),
        a_elasticsearch=Elasticsearch(),
    )
    multiplicity = Quantity(
        type=np.int32,
        description=(
            'Number of symmetry-equivalent atomic sites in the unit cell represented '
            'by this record.'
        ),
        a_elasticsearch=Elasticsearch(),
    )
    chemical_group = Quantity(
        type=str,
        description=(
            'Primary chemical group / functional group assigned to this atomic site '
            "(e.g. 'benzene', 'carboxylic', 'alkane', 'water')."
        ),
        a_elasticsearch=Elasticsearch(),
    )
    atom_types = Quantity(
        type=str,
        shape=['*'],
        description=(
            'Normalized chemical-environment / atom-role tags assigned to this atomic '
            "site (e.g. 'aromatic_C', 'methyl_C', 'carboxyl_O', 'aromatic')."
        ),
        a_elasticsearch=Elasticsearch(),
    )

    # Magnetic shielding invariants (Haeberlen / Herzfeld-Berger)
    magnetic_shielding_isotropy = Quantity(
        type=np.float64,
        unit='ppm',
        a_eln=dict(defaultDisplayUnit='ppm'),
        description='Isotropic magnetic shielding for this atomic site.',
        a_elasticsearch=Elasticsearch(),
    )
    magnetic_shielding_anisotropy = Quantity(
        type=np.float64,
        unit='ppm',
        a_eln=dict(defaultDisplayUnit='ppm'),
        description=(
            'Magnetic shielding anisotropy (Haeberlen convention) for this site.'
        ),
        a_elasticsearch=Elasticsearch(),
    )
    magnetic_shielding_reduced_anisotropy = Quantity(
        type=np.float64,
        unit='ppm',
        a_eln=dict(defaultDisplayUnit='ppm'),
        description='Reduced magnetic shielding anisotropy for this atomic site.',
        a_elasticsearch=Elasticsearch(),
    )
    magnetic_shielding_asymmetry = Quantity(
        type=np.float64,
        unit='dimensionless',
        description=(
            'Magnetic shielding asymmetry parameter (eta) for this atomic site.'
        ),
        a_elasticsearch=Elasticsearch(),
    )
    magnetic_shielding_span = Quantity(
        type=np.float64,
        unit='ppm',
        a_eln=dict(defaultDisplayUnit='ppm'),
        description='Magnetic shielding span (Omega) for this atomic site.',
        a_elasticsearch=Elasticsearch(),
    )
    magnetic_shielding_skew = Quantity(
        type=np.float64,
        unit='dimensionless',
        description='Magnetic shielding skew (kappa) for this atomic site.',
        a_elasticsearch=Elasticsearch(),
    )

    # Electric field gradient invariants
    efg_vzz = Quantity(
        type=np.float64,
        unit='a_u_efg',
        description=(
            'Largest principal component (Vzz) of the electric field gradient tensor.'
        ),
        a_elasticsearch=Elasticsearch(metrics={'min': 'min', 'max': 'max'}),
    )
    efg_cq = Quantity(
        type=np.float64,
        unit='MHz',
        a_eln=dict(defaultDisplayUnit='MHz'),
        description=(
            'Quadrupole coupling constant Cq = e*Q*Vzz/h computed using the default '
            'quadrupolar NMR isotope for this element.'
        ),
        a_elasticsearch=Elasticsearch(),
    )
    efg_cq_isotope = Quantity(
        type=str,
        description=(
            'Default quadrupolar NMR isotope used to compute efg_cq '
            "(e.g. '2H', '11B', '14N', '17O', '23Na', '27Al')."
        ),
        a_elasticsearch=Elasticsearch(),
    )
    efg_asymmetry = Quantity(
        type=np.float64,
        unit='dimensionless',
        description='Quadrupolar asymmetry parameter (eta_Q) of the EFG tensor.',
        a_elasticsearch=Elasticsearch(),
    )


class SpectroscopicPropertiesExtension(BaseSpectroscopicProperties):
    """Extend NOMAD's static `results.properties.spectroscopic` section with
    a nested `nmr_sites` list so Elasticsearch indexes per-site NMR quantities
    as true `nested` documents, plus entry-level `chemical_groups`."""

    m_def = Section(extends_base_section=True)

    chemical_groups = Quantity(
        type=str,
        shape=['*'],
        description=(
            'Unique chemical groups / functional groups present across atomic sites '
            "in this entry (e.g. 'benzene', 'carboxylic', 'alkane', 'water'). "
            'Downstream atom-typing normalizers running after CCPNCNormalizer should '
            'also update this field when populating nmr_sites[].chemical_group.'
        ),
        a_elasticsearch=Elasticsearch(),
    )

    nmr_sites = SubSection(
        sub_section=NMRSite.m_def,
        repeats=True,
        key_quantity='site_label',
        description=(
            'Per-site NMR magnetic shielding, EFG, and atom-type search records.'
        ),
        a_elasticsearch=Elasticsearch(nested=True),
    )


# Define the CCPNCSimulation class holding CCP-NC specific metadata
class CCPNCSimulation(Simulation):
    ccpnc_metadata = SubSection(section_def=CCPNCMetadata)
    model_method = SubSection(sub_section=DFT.m_def, repeats=True)

    # Add reference to the metadata ELN entry
    metadata_eln_reference = Quantity(
        type=Reference(CCPNCMetadataELN.m_def),
        description='Reference to the external metadata ELN entry',
    )


m_package.__init_metainfo__()
