//! The variants of a locus: their type, reference region and graph nodes (port of
//! `locus/VariantSpecification.{hh,cpp}`).

use std::fmt;

use graphtools::NodeId;

use crate::core::genomic_region::GenomicRegion;
use crate::{Error, Result};

/// `locus/VariantSpecification.hh:42-46`
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum VariantType {
    Repeat,
    SmallVariant,
}

impl fmt::Display for VariantType {
    /// `locus/VariantSpecification.cpp:67-79`
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            VariantType::SmallVariant => "SmallVariant",
            VariantType::Repeat => "Repeat",
        })
    }
}

/// `locus/VariantSpecification.hh:48-56`
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum VariantSubtype {
    CommonRepeat,
    RareRepeat,
    Insertion,
    Deletion,
    Swap,
    Smn,
}

impl fmt::Display for VariantSubtype {
    /// `locus/VariantSpecification.cpp:81-106`
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            VariantSubtype::RareRepeat => "RareRepeat",
            VariantSubtype::CommonRepeat => "Repeat",
            VariantSubtype::Deletion => "Deletion",
            VariantSubtype::Insertion => "Insertion",
            VariantSubtype::Swap => "Swap",
            VariantSubtype::Smn => "SMN",
        })
    }
}

/// `locus/VariantSpecification.hh:58-73`
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct VariantClassification {
    pub variant_type: VariantType,
    pub subtype: VariantSubtype,
}

impl VariantClassification {
    pub fn new(variant_type: VariantType, subtype: VariantSubtype) -> Self {
        Self {
            variant_type,
            subtype,
        }
    }
}

impl fmt::Display for VariantClassification {
    /// "type/subtype" (`locus/VariantSpecification.cpp:108-112`)
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}/{}", self.variant_type, self.subtype)
    }
}

/// One variant of a locus (`locus/VariantSpecification.hh:75-116`).
#[derive(Debug, Clone)]
pub struct VariantSpecification {
    id: String,
    classification: VariantClassification,
    reference_locus: GenomicRegion,
    nodes: Vec<NodeId>,
    optional_ref_node: Option<NodeId>,
    reference_repeat_purity: f64,
}

impl VariantSpecification {
    /// Fails if the classification and the reference node disagree (see [`Self::assert_consistency`]). Port of the
    /// constructor (`locus/VariantSpecification.hh:78-90`).
    pub fn new(
        id: String,
        classification: VariantClassification,
        reference_locus: GenomicRegion,
        nodes: Vec<NodeId>,
        optional_ref_node: Option<NodeId>,
        reference_repeat_purity: f64,
    ) -> Result<Self> {
        let variant_spec = Self {
            id,
            classification,
            reference_locus,
            nodes,
            optional_ref_node,
            reference_repeat_purity,
        };
        variant_spec.assert_consistency()?;
        Ok(variant_spec)
    }

    pub fn id(&self) -> &str {
        &self.id
    }

    pub fn classification(&self) -> VariantClassification {
        self.classification
    }

    pub fn reference_locus(&self) -> &GenomicRegion {
        &self.reference_locus
    }

    pub fn nodes(&self) -> &[NodeId] {
        &self.nodes
    }

    /// The node that matches the reference: the repeat node of a repeat, the reference allele of a deletion or swap,
    /// and none for an insertion.
    pub fn optional_ref_node(&self) -> Option<NodeId> {
        self.optional_ref_node
    }

    /// Fraction of the reference repeat-region bases that match a perfect repeat of the catalog motif; -1.0 if not
    /// computed (a variant other than a repeat, or `--disable-quality-metrics`), in which case the JSON writer omits it.
    pub fn reference_repeat_purity(&self) -> f64 {
        self.reference_repeat_purity
    }

    /// A repeat must be a common or rare repeat, a deletion, swap or SMN variant must have a reference node, and an
    /// insertion must not. Port of `assertConsistency` (`locus/VariantSpecification.cpp:34-65`).
    pub fn assert_consistency(&self) -> Result<()> {
        let subtype = self.classification.subtype;
        let variant_is_valid = match self.classification.variant_type {
            VariantType::Repeat => {
                matches!(
                    subtype,
                    VariantSubtype::CommonRepeat | VariantSubtype::RareRepeat
                )
            }
            VariantType::SmallVariant => match subtype {
                VariantSubtype::Deletion | VariantSubtype::Swap | VariantSubtype::Smn => {
                    self.optional_ref_node.is_some()
                }
                VariantSubtype::Insertion => self.optional_ref_node.is_none(),
                VariantSubtype::CommonRepeat | VariantSubtype::RareRepeat => false,
            },
        };
        if variant_is_valid {
            Ok(())
        } else {
            Err(Error::unusable_locus(
                "locus_definition_ref_bases_mismatch_reference",
                format!("Definition of variant {self} is inconsistent"),
            ))
        }
    }
}

impl fmt::Display for VariantSpecification {
    /// `locus/VariantSpecification.cpp:114-121`
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "ID={};classification={};ReferenceLocus={};optionalRefNode=",
            self.id, self.classification, self.reference_locus
        )?;
        match self.optional_ref_node {
            Some(node) => write!(f, "{node}"),
            None => f.write_str("None"),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn variant(
        variant_type: VariantType,
        subtype: VariantSubtype,
        ref_node: Option<NodeId>,
    ) -> Result<VariantSpecification> {
        VariantSpecification::new(
            "V".to_string(),
            VariantClassification::new(variant_type, subtype),
            GenomicRegion::new(0, 100, 110),
            vec![1, 2],
            ref_node,
            -1.0,
        )
    }

    #[test]
    fn consistent_variants_are_accepted() {
        use VariantSubtype::*;
        assert!(variant(VariantType::Repeat, CommonRepeat, Some(1)).is_ok());
        assert!(variant(VariantType::Repeat, RareRepeat, None).is_ok());
        for subtype in [Deletion, Swap, Smn] {
            assert!(variant(VariantType::SmallVariant, subtype, Some(1)).is_ok());
            assert!(variant(VariantType::SmallVariant, subtype, None).is_err());
        }
        assert!(variant(VariantType::SmallVariant, Insertion, None).is_ok());
    }

    #[test]
    fn inconsistent_variants_are_rejected_with_their_description() {
        use VariantSubtype::*;
        assert_eq!(
            variant(VariantType::SmallVariant, Insertion, Some(2))
                .unwrap_err()
                .to_string(),
            "Definition of variant ID=V;classification=SmallVariant/Insertion;ReferenceLocus=(0):100-110;\
             optionalRefNode=2 is inconsistent"
        );
        assert_eq!(
            variant(VariantType::Repeat, Swap, None)
                .unwrap_err()
                .to_string(),
            "Definition of variant ID=V;classification=Repeat/Swap;ReferenceLocus=(0):100-110;optionalRefNode=None \
             is inconsistent"
        );
        assert!(variant(VariantType::SmallVariant, CommonRepeat, Some(1)).is_err());
    }
}
