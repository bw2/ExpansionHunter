// Where the port deliberately checks PlotReadVisualization conditions differently from the oracle, for the harnesses
// that compare them.
//
// The oracle checks every condition against the locus's first repeat with a genotype, so the Rust side gives each
// condition an ApplyTo that picks that repeat. If no repeat has a genotype, the oracle checks another genotype or a size
// of 0, while the port meets no condition, since REViewer can't draw such a locus. The harnesses leave out that case.
#pragma once

#include <algorithm>

#include "locus/LocusFindings.hh"
#include "locus/LocusSpecification.hh"
#include "locus/VariantFindings.hh"

inline bool
anyRepeatHasGenotype(const ehunter::LocusSpecification& spec, const ehunter::LocusFindings& findings)
{
    return std::any_of(
        spec.variantSpecs().begin(), spec.variantSpecs().end(),
        [&findings](const ehunter::VariantSpecification& variantSpec)
        {
            const auto entry = findings.findingsForEachVariant.find(variantSpec.id());
            const auto* repeatFindings = entry == findings.findingsForEachVariant.end()
                ? nullptr
                : dynamic_cast<const ehunter::RepeatFindings*>(entry->second.get());
            return variantSpec.classification().type == ehunter::VariantType::kRepeat && repeatFindings != nullptr
                && repeatFindings->optionalGenotype();
        });
}
