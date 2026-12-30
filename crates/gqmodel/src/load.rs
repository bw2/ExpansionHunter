//! Model JSON loading: typed serde deserialization of format v3 (compact nodes, logit calibration, stacked q head)
//! and legacy v2 (object nodes, isotonic calibration), with every validation of the C++ SAX loader
//! (`GenotypeQualityModel.cpp:238-1275`). Trees are validated and appended to their head's flat forest as they are
//! parsed, so the 25 MB model JSON never exists as a DOM.

use std::fmt;
use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::Path;

use flate2::bufread::MultiGzDecoder;
use serde::de::{self, DeserializeSeed, Deserializer, IgnoredAny, MapAccess, SeqAccess, Visitor};
use serde::Deserialize;
use serde_json::{Number, Value};

use crate::{
    Calibration, DirectionHead, Error, Forest, GenotypeQualityModel, Isotonic, LogitCalibrator,
    Node, QHead, RegimeModel,
};

/// Every loader error message starts with this (`GenotypeQualityModel.cpp:963-967, 1246`).
const PREFIX: &str = "genotype-quality model: ";

/// A serde error carrying a loader message.
fn custom<E: de::Error>(msg: impl fmt::Display) -> E {
    E::custom(format_args!("{PREFIX}{msg}"))
}

/// Parses and validates a model (`parseModelFromStream` and `finalizeModel`, `GenotypeQualityModel.cpp:385-400,
/// 1238-1254`). `source` names the input in JSON syntax errors. The canonical feature map is resolved separately.
pub(crate) fn parse(reader: impl Read, source: &str) -> Result<GenotypeQualityModel, Error> {
    let json: ModelJson = serde_json::from_reader(reader).map_err(|e| {
        let msg = e.to_string();
        if msg.starts_with(PREFIX) {
            Error(msg)
        } else {
            Error(format!("{PREFIX}JSON parse error in {source}: {msg}"))
        }
    })?;
    json.into_model()
        .map_err(|msg| Error(format!("{PREFIX}{msg}")))
}

/// Reads a plain or gzipped model file, detecting gzip from its magic bytes like gzopen, and names the model after
/// the file (`loadGenotypeQualityModel`, `GenotypeQualityModel.cpp:1264-1275`).
pub(crate) fn read_path(path: &Path) -> Result<GenotypeQualityModel, Error> {
    let source = path.display().to_string();
    let file = File::open(path).map_err(|_| Error(format!("{PREFIX}cannot open {source}")))?;
    let mut reader = BufReader::with_capacity(1 << 16, file);
    let head = reader
        .fill_buf()
        .map_err(|_| Error(format!("{PREFIX}error reading {source}")))?;
    let mut model = if head.starts_with(&[0x1f, 0x8b]) {
        parse(BufReader::new(MultiGzDecoder::new(reader)), &source)?
    } else {
        parse(reader, &source)?
    };
    model.version = version_from_path(&source);
    Ok(model)
}

/// A model file's version: its basename without a trailing `.gz` and then `.json` (`modelVersionFromPath`,
/// `GenotypeQualityModel.cpp:36-49`).
pub(crate) fn version_from_path(path: &str) -> String {
    let mut name = path.rsplit(['/', '\\']).next().unwrap_or(path);
    if name.len() > 3 {
        name = name.strip_suffix(".gz").unwrap_or(name);
    }
    if name.len() > 5 {
        name = name.strip_suffix(".json").unwrap_or(name);
    }
    name.to_string()
}

// The JSON document. Every field is optional here so that a missing one gets the C++ loader's message; unknown keys
// are ignored, as the C++ loader skips them.

#[derive(Deserialize)]
struct ModelJson {
    format_version: Option<Number>,
    feature_names: Option<FeatureNamesJson>,
    genotyping_regimes: Option<RegimesJson>,
}

#[derive(Deserialize)]
struct FeatureNamesJson {
    quick: Option<Vec<String>>,
    full: Option<Vec<String>>,
}

#[derive(Deserialize)]
struct RegimesJson {
    quick: Option<RegimeJson>,
    full_spanning: Option<RegimeJson>,
    full_nonspanning: Option<RegimeJson>,
}

#[derive(Deserialize)]
struct RegimeJson {
    q_median: Option<QHeadJson>,
    direction: Option<DirectionJson>,
}

#[derive(Deserialize)]
struct QHeadJson {
    baseline: Option<f64>,
    #[serde(default)]
    uses_direction_raw_proba: bool,
    #[serde(default, deserialize_with = "deserialize_q_trees")]
    trees: Option<Forest>,
}

#[derive(Deserialize)]
struct DirectionJson {
    classes: Option<Vec<String>>,
    baseline: Option<Vec<f64>>,
    #[serde(default, deserialize_with = "deserialize_direction_trees")]
    trees: Option<Forest>,
    calibrators: Option<Vec<IsotonicJson>>,
    /// null counts as absent (`GenotypeQualityModel.cpp:415-418`)
    logit_calibration: Option<LogitJson>,
}

#[derive(Deserialize)]
struct IsotonicJson {
    x: Option<Vec<f64>>,
    y: Option<Vec<f64>>,
    increasing: Option<bool>,
}

#[derive(Deserialize)]
struct LogitJson {
    #[serde(rename = "W")]
    w: Option<Vec<Vec<f64>>>,
    b: Option<Vec<f64>>,
}

// Validation and conversion, in the order the C++ SAX handler checks each object as it closes: inner objects first.

impl ModelJson {
    /// `GenotypeQualityModel.cpp:723-741, 385-400`.
    fn into_model(self) -> Result<GenotypeQualityModel, String> {
        let format_version = self
            .format_version
            .map(|v| v.as_i64().ok_or("format_version must be an integer"))
            .transpose()?;
        let feature_names = self
            .feature_names
            .map(|names| match (names.quick, names.full) {
                (Some(quick), Some(full)) => Ok((quick, full)),
                _ => Err("feature_names missing quick or full"),
            })
            .transpose()?;
        let regimes = self
            .genotyping_regimes
            .map(RegimesJson::into_regimes)
            .transpose()?;
        let (
            Some(format_version),
            Some((feature_names_quick, feature_names_full)),
            Some([quick, full_spanning, full_nonspanning]),
        ) = (format_version, feature_names, regimes)
        else {
            return Err("model JSON missing required top-level field".to_string());
        };
        if format_version != 2 && format_version != 3 {
            return Err(format!("unsupported format_version {format_version}"));
        }
        validate_feature_indices(&quick, feature_names_quick.len())?;
        validate_feature_indices(&full_spanning, feature_names_full.len())?;
        validate_feature_indices(&full_nonspanning, feature_names_full.len())?;
        Ok(GenotypeQualityModel {
            format_version,
            version: String::new(),
            feature_names_quick,
            feature_names_full,
            canonical_indices_quick: Vec::new(),
            canonical_indices_full: Vec::new(),
            quick,
            full_spanning,
            full_nonspanning,
        })
    }
}

impl RegimesJson {
    /// `GenotypeQualityModel.cpp:729-734`.
    fn into_regimes(self) -> Result<[RegimeModel; 3], String> {
        let convert = |regime: Option<RegimeJson>| regime.map(RegimeJson::into_regime).transpose();
        match (
            convert(self.quick)?,
            convert(self.full_spanning)?,
            convert(self.full_nonspanning)?,
        ) {
            (Some(quick), Some(full_spanning), Some(full_nonspanning)) => {
                Ok([quick, full_spanning, full_nonspanning])
            }
            _ => Err(
                "genotyping_regimes missing one of quick, full_spanning, full_nonspanning"
                    .to_string(),
            ),
        }
    }
}

impl RegimeJson {
    /// `GenotypeQualityModel.cpp:717-722`.
    fn into_regime(self) -> Result<RegimeModel, String> {
        let q_median = self.q_median.map(QHeadJson::into_head).transpose()?;
        let direction = self.direction.map(DirectionJson::into_head).transpose()?;
        match (q_median, direction) {
            (Some(q_median), Some(direction)) => Ok(RegimeModel {
                q_median,
                direction,
            }),
            _ => Err("genotyping regime missing q_median or direction".to_string()),
        }
    }
}

impl QHeadJson {
    /// `GenotypeQualityModel.cpp:676-681`.
    fn into_head(self) -> Result<QHead, String> {
        match (self.baseline, self.trees) {
            (Some(baseline), Some(forest)) => Ok(QHead {
                baseline,
                forest,
                uses_direction_raw_proba: self.uses_direction_raw_proba,
            }),
            _ => Err("q_median missing baseline or trees".to_string()),
        }
    }
}

impl DirectionJson {
    /// `GenotypeQualityModel.cpp:682-716`, after each calibrator's own checks (`:604-612, 651-675`).
    fn into_head(self) -> Result<DirectionHead, String> {
        let calibrators = self
            .calibrators
            .map(|calibrators| {
                calibrators
                    .into_iter()
                    .enumerate()
                    .map(|(i, c)| {
                        if i < 3 {
                            c.into_isotonic()
                        } else {
                            Err("direction must have 3 calibrators")
                        }
                    })
                    .collect::<Result<Vec<_>, _>>()
            })
            .transpose()?;
        let logit = self
            .logit_calibration
            .map(LogitJson::into_calibrator)
            .transpose()?;
        let missing = || "direction head missing required field".to_string();
        let (Some(baseline), Some(classes), Some(forest)) =
            (self.baseline, self.classes, self.trees)
        else {
            return Err(missing());
        };
        if calibrators.is_none() && logit.is_none() {
            return Err(missing());
        }
        let baseline: [f64; 3] = baseline
            .try_into()
            .map_err(|_| "direction baseline must have 3 entries")?;
        if classes.len() != 3 {
            return Err("direction classes must have 3 entries".to_string());
        }
        // A duplicate label displaces one of the three required ones, so it is rejected here too
        let position = |name: &str| {
            classes
                .iter()
                .position(|c| c == name)
                .ok_or_else(|| format!("direction classes missing '{name}'"))
        };
        let class_positions = [
            position("OK")?,
            position("TOO_LONG")?,
            position("TOO_SHORT")?,
        ];
        let calibration = match logit {
            Some(logit) => Calibration::Logit(logit),
            None => Calibration::Isotonic(
                calibrators
                    .unwrap_or_default()
                    .try_into()
                    .map_err(|_| "direction must have 3 calibrators")?,
            ),
        };
        Ok(DirectionHead {
            baseline,
            forest,
            calibration,
            class_positions,
        })
    }
}

impl IsotonicJson {
    /// `GenotypeQualityModel.cpp:459-466, 651-668`.
    fn into_isotonic(self) -> Result<Isotonic, &'static str> {
        if self.increasing == Some(false) {
            return Err("isotonic calibrator with increasing=false is not supported");
        }
        let (Some(x), Some(y)) = (self.x, self.y) else {
            return Err("isotonic calibrator missing x or y");
        };
        if x.len() != y.len() {
            return Err("isotonic x/y length mismatch");
        }
        if !x.is_sorted() {
            return Err("isotonic calibrator x knots must be sorted ascending");
        }
        Ok(Isotonic { x, y })
    }
}

impl LogitJson {
    /// `GenotypeQualityModel.cpp:669-675, 836-843, 904-912, 1040-1053`.
    fn into_calibrator(self) -> Result<LogitCalibrator, &'static str> {
        let w = self.w.unwrap_or_default();
        let b = self.b.unwrap_or_default();
        for (row_index, row) in w.iter().enumerate() {
            if row_index >= 3 {
                return Err("logit_calibration.W must have 3 rows");
            }
            if row.len() != 3 {
                return Err("logit_calibration.W row must have 3 entries");
            }
        }
        if b.len() > 3 {
            return Err("logit_calibration.b must have 3 entries");
        }
        if w.len() != 3 || b.len() != 3 {
            return Err("logit_calibration must have 3x3 W and 3-element b");
        }
        Ok(LogitCalibrator {
            w: std::array::from_fn(|r| std::array::from_fn(|c| w[r][c])),
            b: [b[0], b[1], b[2]],
        })
    }
}

/// Checks every split's feature index against the regime's feature count; the q head of a stacked model also sees
/// the 3 raw direction probabilities (`validateGenotypingRegimeFeatureIndices`, `GenotypeQualityModel.cpp:328-346`).
fn validate_feature_indices(regime: &RegimeModel, feature_count: usize) -> Result<(), String> {
    let q_feature_count = if regime.q_median.uses_direction_raw_proba {
        feature_count + 3
    } else {
        feature_count
    };
    for (forest, count) in [
        (&regime.q_median.forest, q_feature_count),
        (&regime.direction.forest, feature_count),
    ] {
        if let Some(node) = forest
            .nodes
            .iter()
            .find(|node| !node.leaf && usize::from(node.feature) >= count)
        {
            return Err(format!(
                "tree feature index {} out of range for a {count}-feature genotypingRegime",
                node.feature
            ));
        }
    }
    Ok(())
}

// Trees

/// A tree node as read, before validation (`PendingNode`, `GenotypeQualityModel.cpp:254-270`). A legacy v2 node is a
/// JSON object with these keys; a compact v3 node fills it from an array (`CompactNode`).
#[derive(Default, Deserialize)]
#[serde(default)]
struct PendingNode {
    leaf: bool,
    value: Option<f64>,
    threshold: Option<f64>,
    feature: Option<i64>,
    missing_left: Option<bool>,
    left: Option<i64>,
    right: Option<i64>,
}

/// Validates one tree and appends it to `forest` (`appendPendingTreeToForest`, `GenotypeQualityModel.cpp:272-326`).
fn append_tree(pending: &[PendingNode], forest: &mut Forest) -> Result<(), String> {
    if pending.is_empty() {
        return Err("tree with no nodes".to_string());
    }
    if pending.len() > usize::from(u16::MAX) {
        return Err("tree exceeds 65535 nodes".to_string());
    }
    if forest.nodes.len() + pending.len() > u32::MAX as usize {
        return Err("forest exceeds 2^32 nodes".to_string());
    }
    let count = pending.len() as i64;
    forest.tree_offsets.push(forest.nodes.len() as u32);
    for (i, pn) in pending.iter().enumerate() {
        let node = if pn.leaf {
            let value = pn.value.ok_or("leaf node missing 'value'")?;
            Node {
                value_or_threshold: value,
                left: 0,
                right: 0,
                feature: 0,
                leaf: true,
                missing_left: false,
            }
        } else {
            let (Some(feature), Some(threshold), Some(missing_left), Some(left), Some(right)) =
                (pn.feature, pn.threshold, pn.missing_left, pn.left, pn.right)
            else {
                return Err("internal node missing required field".to_string());
            };
            // A child must come after its parent, which rules out cycles
            let is_valid_child = |child: i64| child > i as i64 && child < count;
            if !is_valid_child(left) || !is_valid_child(right) {
                return Err("tree child index out of range".to_string());
            }
            let feature = u8::try_from(feature)
                .map_err(|_| format!("tree feature index {feature} out of range"))?;
            Node {
                value_or_threshold: threshold,
                left: left as u16,
                right: right as u16,
                feature,
                leaf: false,
                missing_left,
            }
        };
        forest.nodes.push(node);
    }
    Ok(())
}

/// The q head's `trees`: an array of trees.
fn deserialize_q_trees<'de, D: Deserializer<'de>>(
    deserializer: D,
) -> Result<Option<Forest>, D::Error> {
    let mut forest = Forest::default();
    AppendTrees(&mut forest).deserialize(deserializer)?;
    Ok(Some(forest))
}

/// The direction head's `trees`: one array of 3 trees (one per stored class) per boosting iteration.
fn deserialize_direction_trees<'de, D: Deserializer<'de>>(
    deserializer: D,
) -> Result<Option<Forest>, D::Error> {
    struct TriplesVisitor;

    impl<'de> Visitor<'de> for TriplesVisitor {
        type Value = Forest;

        fn expecting(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
            f.write_str("an array of tree triples")
        }

        fn visit_seq<A: SeqAccess<'de>>(self, mut seq: A) -> Result<Forest, A::Error> {
            let mut forest = Forest::default();
            while let Some(num_trees) = seq.next_element_seed(AppendTrees(&mut forest))? {
                if num_trees != 3 {
                    return Err(custom("direction tree group must have 3 trees"));
                }
            }
            Ok(forest)
        }
    }

    deserializer.deserialize_seq(TriplesVisitor).map(Some)
}

/// Appends each tree of a JSON array to the forest as it is parsed and returns the number of trees.
struct AppendTrees<'a>(&'a mut Forest);

impl<'de> DeserializeSeed<'de> for AppendTrees<'_> {
    type Value = usize;

    fn deserialize<D: Deserializer<'de>>(self, deserializer: D) -> Result<usize, D::Error> {
        deserializer.deserialize_seq(self)
    }
}

impl<'de> Visitor<'de> for AppendTrees<'_> {
    type Value = usize;

    fn expecting(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str("an array of trees")
    }

    fn visit_seq<A: SeqAccess<'de>>(self, mut seq: A) -> Result<usize, A::Error> {
        let mut num_trees = 0;
        while let Some(PendingTree(nodes)) = seq.next_element()? {
            append_tree(&nodes, self.0).map_err(custom)?;
            num_trees += 1;
        }
        Ok(num_trees)
    }
}

/// One tree's nodes: a compact v3 array of nodes, or a legacy v2 `{"nodes": [...]}` object.
struct PendingTree(Vec<PendingNode>);

impl<'de> Deserialize<'de> for PendingTree {
    fn deserialize<D: Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        deserializer.deserialize_any(PendingTreeVisitor)
    }
}

struct PendingTreeVisitor;

impl<'de> Visitor<'de> for PendingTreeVisitor {
    type Value = PendingTree;

    fn expecting(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str("a tree (an array of compact nodes or an object with 'nodes')")
    }

    fn visit_seq<A: SeqAccess<'de>>(self, mut seq: A) -> Result<PendingTree, A::Error> {
        let mut nodes = Vec::new();
        while let Some(CompactNode(node)) = seq.next_element()? {
            nodes.push(node);
        }
        Ok(PendingTree(nodes))
    }

    fn visit_map<A: MapAccess<'de>>(self, map: A) -> Result<PendingTree, A::Error> {
        #[derive(Deserialize)]
        struct LegacyTree {
            nodes: Option<Vec<PendingNode>>,
        }

        let tree = LegacyTree::deserialize(de::value::MapAccessDeserializer::new(map))?;
        tree.nodes
            .map(PendingTree)
            .ok_or_else(|| custom("tree missing 'nodes'"))
    }
}

/// A compact v3 node: `[value]` for a leaf, or `[feature, threshold, missing_left, left, right]` where missing_left
/// is a bool or an integer (nonzero = true) (`GenotypeQualityModel.cpp:433-443, 879-899, 1054-1098`). Like nlohmann's
/// SAX events, `Number::as_i64` takes only a number written as an integer that fits in an i64: 1.0 and 1e2 are floats
/// (`GenotypeQualityModel.cpp:470-484`).
struct CompactNode(PendingNode);

impl<'de> Deserialize<'de> for CompactNode {
    fn deserialize<D: Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        deserializer.deserialize_seq(CompactNodeVisitor)
    }
}

struct CompactNodeVisitor;

impl<'de> Visitor<'de> for CompactNodeVisitor {
    type Value = CompactNode;

    fn expecting(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str("a compact tree node array")
    }

    fn visit_seq<A: SeqAccess<'de>>(self, mut seq: A) -> Result<CompactNode, A::Error> {
        let wrong_length = || custom("compact tree node must have 1 or 5 elements");
        let integer = |n: Number, msg: &str| n.as_i64().ok_or_else(|| custom(msg));
        let first: Number = seq.next_element()?.ok_or_else(wrong_length)?;
        let Some(threshold) = seq.next_element::<Number>()? else {
            return Ok(CompactNode(PendingNode {
                leaf: true,
                value: first.as_f64(),
                ..PendingNode::default()
            }));
        };
        let missing_left = match seq.next_element()?.ok_or_else(wrong_length)? {
            Value::Bool(missing_left) => missing_left,
            value => match value.as_i64() {
                Some(missing_left) => missing_left != 0,
                None => return Err(custom("compact node missing_left must be 0, 1, or bool")),
            },
        };
        let left = integer(
            seq.next_element()?.ok_or_else(wrong_length)?,
            "compact node left must be an integer",
        )?;
        let right = integer(
            seq.next_element()?.ok_or_else(wrong_length)?,
            "compact node right must be an integer",
        )?;
        if seq.next_element::<IgnoredAny>()?.is_some() {
            return Err(custom("compact tree node has too many elements"));
        }
        Ok(CompactNode(PendingNode {
            leaf: false,
            value: None,
            threshold: threshold.as_f64(),
            feature: Some(integer(
                first,
                "compact internal node feature must be an integer",
            )?),
            missing_left: Some(missing_left),
            left: Some(left),
            right: Some(right),
        }))
    }
}
