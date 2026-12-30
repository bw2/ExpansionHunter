//! Drawing lane plots as SVG (port of `reviewer/GenerateSvg.{hh,cpp}`). The text is byte for byte the C++ output.

use std::io::Write as _;

use crate::reviewer::lane_plot::{FeatureType, Lane, LanePlot};
use crate::util::strings::format_like_ostream;
use crate::{Error, Result};

const SPACING_BETWEEN_LANES: i32 = 5;
const SPACING_BETWEEN_LANE_PLOTS: i32 = 50;
const BASE_WIDTH: i32 = 10;
const PLOT_PAD_X: i32 = 10;
const PLOT_PAD_Y: i32 = 5;

/// Appends formatted text to the SVG bytes; writing to a `Vec` cannot fail
macro_rules! put {
    ($out:expr, $($arg:tt)*) => {
        $out.write_fmt(format_args!($($arg)*)).expect("writing to memory")
    };
}

/// `drawRect`, `reviewer/GenerateSvg.cpp:41-50`
#[allow(clippy::too_many_arguments)]
fn draw_rect(
    out: &mut Vec<u8>,
    x: i32,
    y: i32,
    width: i32,
    height: i32,
    fill: &str,
    stroke: &str,
    opacity: f64,
) {
    put!(out, "<rect x=\"{x}\" y=\"{y}\"");
    put!(out, " width=\"{width}\" height=\"{height}\"");
    put!(out, " stroke=\"{stroke}\"");
    put!(out, " fill=\"{fill}\"");
    put!(out, " opacity=\"{}\"", format_like_ostream(opacity));
    put!(out, " />\n");
}

/// A box whose left or right side is a jagged break, drawn from the corner above the break (`drawRectWithLeftBreak` and
/// `drawRectWithRightBreak`, `reviewer/GenerateSvg.cpp:52-88`)
#[allow(clippy::too_many_arguments)]
fn draw_rect_with_break(
    out: &mut Vec<u8>,
    break_is_on_left: bool,
    x: i32,
    y: i32,
    width: i32,
    height: i32,
    fill: &str,
    stroke: &str,
) {
    // The way back of a left break is written as the C++ does, a minus sign and the width, so "-0" for a zero width
    let (start_x, way_out, way_back, notch) = if break_is_on_left {
        (x, width, format!("-{width}"), 5)
    } else {
        (
            x.wrapping_add(width),
            width.wrapping_neg(),
            width.to_string(),
            -5,
        )
    };
    let quarter = -height / 4;
    put!(out, "<path d=\"");
    put!(out, "M {start_x} {y} ");
    put!(out, "h {way_out} ");
    put!(out, "v {height} ");
    put!(out, "h {way_back} ");
    put!(out, "l {notch} {quarter} ");
    put!(out, "l {} {quarter} ", -notch);
    put!(out, "l {notch} {quarter} ");
    put!(out, "Z\"");
    put!(out, " fill=\"{fill}\"");
    put!(out, " stroke=\"{stroke}\"");
    put!(out, "/>\n");
}

/// `drawLine`, `reviewer/GenerateSvg.cpp:90-97`
fn draw_line(out: &mut Vec<u8>, x: i32, y: i32, width: i32, height: i32, stroke: &str) {
    let line_y = y.wrapping_add(height / 2);
    put!(out, "<line ");
    put!(out, "x1=\"{x}\" y1=\"{line_y}\" ");
    put!(out, "x2=\"{}\" y2=\"{line_y}\" ", x.wrapping_add(width));
    put!(out, "stroke=\"{stroke}\" ");
    put!(out, "/>\n");
}

/// One base letter, colored by base, with no line break after it (`drawLetter`, `reviewer/GenerateSvg.cpp:99-126`)
fn draw_letter(out: &mut Vec<u8>, x: i32, y: i32, width: i32, height: i32, letter: u8) {
    let color = match letter {
        b'A' => "#FF6347",
        b'T' => "#FCA100",
        b'C' => "#393939",
        b'G' => "#2F8734",
        _ => "black",
    };
    put!(
        out,
        "<text x=\"{}\" y=\"{}\"",
        x.wrapping_add(width / 2),
        y.wrapping_add(height / 2)
    );
    put!(out, " dy=\"0.25em\"");
    put!(out, " text-anchor=\"middle\"");
    put!(out, " font-family=\"monospace\"");
    put!(out, " font-size=\"11px\"");
    put!(out, " stroke=\"{color}\"");
    put!(out, ">");
    out.push(letter);
    put!(out, "</text>");
}

/// One letter per label byte across the width, skipping blanks (`drawText`, `reviewer/GenerateSvg.cpp:128-140`). An
/// empty label draws nothing (the C++ divides by its length).
fn draw_text(out: &mut Vec<u8>, x: i32, y: i32, width: i32, height: i32, text: &[u8]) {
    if text.is_empty() {
        return;
    }
    let letter_width = width / text.len() as i32;
    for (letter_index, &letter) in text.iter().enumerate() {
        // A blank letter draws nothing, and reads label every matched base with one, so writing these <text>
        // elements made up most of each SVG's size
        if letter != b' ' {
            let letter_x = x.wrapping_add(letter_width.wrapping_mul(letter_index as i32));
            draw_letter(out, letter_x, y, letter_width, height, letter);
        }
    }
}

/// `drawArrows`, `reviewer/GenerateSvg.cpp:142-164`
fn draw_arrows(
    out: &mut Vec<u8>,
    x: i32,
    y: i32,
    width: i32,
    height: i32,
    stroke: &str,
    text: Option<&[u8]>,
) {
    let middle_x = x.wrapping_add(width / 2);
    let middle_y = y.wrapping_add(height / 2);
    put!(out, "<line x1=\"{x}\" y1=\"{middle_y}\"");
    put!(out, " x2=\"{}\" y2=\"{middle_y}\"", x.wrapping_add(width));
    put!(out, " stroke=\"{stroke}\"");
    put!(
        out,
        " marker-start=\"url(#arrow)\" marker-end=\"url(#arrow)\" />\n"
    );

    if let Some(text) = text {
        put!(out, "<text x=\"{middle_x}\" y=\"{middle_y}\"");
        put!(out, " dy=\"0.25em\"");
        put!(
            out,
            " text-anchor=\"middle\" font-family=\"monospace\" font-size=\"13px\""
        );
        put!(out, " style=\"stroke:white; stroke-width:1.0em\" >");
        out.extend_from_slice(text);
        put!(out, "</text>\n");

        put!(out, "<text x=\"{middle_x}\" y=\"{middle_y}\"");
        put!(out, " dy=\"0.25em\"");
        put!(
            out,
            " text-anchor=\"middle\" font-family=\"monospace\" font-size=\"13px\""
        );
        put!(out, " font-weight=\"lighter\" stroke=\"{stroke}\" >");
        out.extend_from_slice(text);
        put!(out, "</text>\n");
    }
}

/// A vertical line, with two spaces before its `style` attribute (`drawVerticalLine`, `reviewer/GenerateSvg.cpp:166-173`)
fn draw_vertical_line(out: &mut Vec<u8>, x: i32, y: i32, height: i32, stroke: &str) {
    put!(out, "<line ");
    put!(out, "x1=\"{x}\" y1=\"{y}\" ");
    put!(out, "x2=\"{x}\" y2=\"{}\" ", y.wrapping_add(height));
    put!(out, " style=\"stroke:{stroke}; stroke-width:3px\"");
    put!(out, "/>\n");
}

/// `drawLane`, `reviewer/GenerateSvg.cpp:175-227`
fn draw_lane(out: &mut Vec<u8>, x_pos_start: i32, y_pos: i32, lane: &Lane) {
    for segment in &lane.segments {
        let mut x_pos = x_pos_start.wrapping_add(segment.start.wrapping_mul(BASE_WIDTH));
        for feature in &segment.features {
            let feature_width = feature.length.wrapping_mul(BASE_WIDTH);
            let label = feature.label.as_deref();
            match feature.feature_type {
                FeatureType::Rect => {
                    draw_rect(
                        out,
                        x_pos,
                        y_pos,
                        feature_width,
                        lane.height,
                        feature.fill,
                        feature.stroke,
                        segment.opacity,
                    );
                    if let Some(label) = label {
                        draw_text(out, x_pos, y_pos, feature_width, lane.height, label);
                    }
                }
                FeatureType::RectWithLeftBreak | FeatureType::RectWithRightBreak => {
                    draw_rect_with_break(
                        out,
                        feature.feature_type == FeatureType::RectWithLeftBreak,
                        x_pos,
                        y_pos,
                        feature_width,
                        lane.height,
                        feature.fill,
                        feature.stroke,
                    );
                    if let Some(label) = label {
                        draw_text(out, x_pos, y_pos, feature_width, lane.height, label);
                    }
                }
                FeatureType::Line => draw_line(
                    out,
                    x_pos,
                    y_pos,
                    feature_width,
                    lane.height,
                    feature.stroke,
                ),
                FeatureType::Arrows => draw_arrows(
                    out,
                    x_pos,
                    y_pos,
                    feature_width,
                    lane.height,
                    feature.stroke,
                    label,
                ),
                FeatureType::VerticalLine => {
                    draw_vertical_line(out, x_pos, y_pos, lane.height, feature.stroke)
                }
            }
            x_pos = x_pos.wrapping_add(feature_width);
        }
    }
}

/// The widest segment end, in pixels (`getPlotWidth`, `reviewer/GenerateSvg.cpp:229-244`)
fn get_plot_width(lane_plots: &[LanePlot]) -> i32 {
    let max_lane_width = lane_plots
        .iter()
        .flatten()
        .flat_map(|lane| &lane.segments)
        .fold(0, |width, segment| width.max(segment.end));
    max_lane_width.wrapping_mul(BASE_WIDTH)
}

/// `getPlotHeight`, `reviewer/GenerateSvg.cpp:246-263`
fn get_plot_height(lane_plots: &[LanePlot]) -> i32 {
    let mut plot_height = 0i32;
    for lane_plot in lane_plots {
        if plot_height != 0 {
            plot_height = plot_height.wrapping_add(SPACING_BETWEEN_LANE_PLOTS);
        }
        for lane in lane_plot {
            plot_height = plot_height.wrapping_add(lane.height);
        }
        plot_height =
            plot_height.wrapping_add((lane_plot.len() as i32).wrapping_mul(SPACING_BETWEEN_LANES));
    }
    plot_height
}

const SVG_DEFS: &str = "<defs>\n\
    \x20   <linearGradient id=\"BlueWhiteBlue\" x1=\"0%\" y1=\"0%\" x2=\"0%\" y2=\"100%\">\n\
    \x20     <stop offset=\"0%\" style=\"stop-color:#8da0cb;stop-opacity:0.8\" />\n\
    \x20     <stop offset=\"50%\" style=\"stop-color:#8da0cb;stop-opacity:0.1\" />\n\
    \x20     <stop offset=\"100%\" style=\"stop-color:#8da0cb;stop-opacity:0.8\" />\n\
    \x20   </linearGradient>\n\
    \x20   <linearGradient id=\"OrangeWhiteOrange\" x1=\"0%\" y1=\"0%\" x2=\"0%\" y2=\"100%\">\n\
    \x20     <stop offset=\"0%\" style=\"stop-color:#fc8d62;stop-opacity:0.8\" />\n\
    \x20     <stop offset=\"50%\" style=\"stop-color:#fc8d62;stop-opacity:0.1\" />\n\
    \x20     <stop offset=\"100%\" style=\"stop-color:#fc8d62;stop-opacity:0.8\" />\n\
    \x20   </linearGradient>\n\
    \x20   <linearGradient id=\"GreenWhiteGreen\" x1=\"0%\" y1=\"0%\" x2=\"0%\" y2=\"100%\">\n\
    \x20     <stop offset=\"0%\" style=\"stop-color:#66c2a5;stop-opacity:0.8\" />\n\
    \x20     <stop offset=\"50%\" style=\"stop-color:#66c2a5;stop-opacity:0.1\" />\n\
    \x20     <stop offset=\"100%\" style=\"stop-color:#66c2a5;stop-opacity:0.8\" />\n\
    \x20   </linearGradient>\n\
    \x20   <marker id=\"arrow\" viewBox=\"0 0 10 10\" refX=\"9\" refY=\"5\"\n\
    \x20       markerWidth=\"6\" markerHeight=\"6\"\n\
    \x20       orient=\"auto-start-reverse\">\n\
    \x20     <path d=\"M 0 0 L 10 5 L 0 10 z\" />\n\
    \x20   </marker></defs>";

/// The SVG text of the lane plots, one below the other (the drawing in `generateSvg`, `reviewer/GenerateSvg.cpp:265-321`).
/// The text is bytes because each label byte is drawn as one letter.
pub fn render_svg(lane_plots: &[LanePlot]) -> Vec<u8> {
    let plot_width = get_plot_width(lane_plots).wrapping_add(2 * PLOT_PAD_X);
    let plot_height = get_plot_height(lane_plots).wrapping_add(2 * PLOT_PAD_Y);

    let mut out = Vec::new();
    put!(
        out,
        "<svg width=\"{plot_width}\" height=\"{plot_height}\" xmlns=\"http://www.w3.org/2000/svg\">\n"
    );
    out.extend_from_slice(SVG_DEFS.as_bytes());

    let mut y_pos = PLOT_PAD_Y;
    for lane_plot in lane_plots {
        for lane in lane_plot {
            draw_lane(&mut out, PLOT_PAD_X, y_pos, lane);
            y_pos = y_pos
                .wrapping_add(lane.height)
                .wrapping_add(SPACING_BETWEEN_LANES);
        }
        y_pos = y_pos.wrapping_add(SPACING_BETWEEN_LANE_PLOTS);
    }

    out.extend_from_slice(b"</svg>\n");
    out
}

/// Writes the lane plots as an SVG file at `output_path` (`generateSvg`, `reviewer/GenerateSvg.cpp:265-323`). Fails
/// with "Unable to open <path>" when the file cannot be written.
pub fn generate_svg(lane_plots: &[LanePlot], output_path: &str) -> Result<()> {
    std::fs::write(output_path, render_svg(lane_plots))
        .map_err(|_| Error::msg(format!("Unable to open {output_path}")))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::reviewer::lane_plot::{Feature, Segment};

    #[test]
    fn every_feature_type_is_drawn_like_the_cpp() {
        let mut rect = Feature::new(FeatureType::Rect, 2, "#cdcdcd", "none");
        rect.label = Some(b"A ".to_vec());
        let mut left = Feature::new(
            FeatureType::RectWithLeftBreak,
            1,
            "url(#BlueWhiteBlue)",
            "black",
        );
        left.label = Some(b"T".to_vec());
        let mut right = Feature::new(
            FeatureType::RectWithRightBreak,
            1,
            "url(#BlueWhiteBlue)",
            "black",
        );
        right.label = Some(b"N".to_vec());
        let mut arrows = Feature::new(FeatureType::Arrows, 3, "black", "black");
        arrows.label = Some(b"1 units".to_vec());
        let lane_plots = vec![vec![
            Lane {
                height: 12,
                segments: vec![Segment::new(1, vec![arrows], 1.0)],
            },
            Lane {
                height: 18,
                segments: vec![Segment::new(0, vec![left, right], 1.0)],
            },
            Lane {
                height: 10,
                segments: vec![Segment::new(
                    0,
                    vec![
                        rect,
                        Feature::new(FeatureType::Line, 1, "none", "black"),
                        Feature::new(FeatureType::VerticalLine, 0, "none", "black"),
                    ],
                    0.7,
                )],
            },
        ]];

        let expected = String::from("<svg width=\"60\" height=\"65\" xmlns=\"http://www.w3.org/2000/svg\">\n")
            + SVG_DEFS
            + "<line x1=\"20\" y1=\"11\" x2=\"50\" y2=\"11\" stroke=\"black\" marker-start=\"url(#arrow)\" \
               marker-end=\"url(#arrow)\" />\n"
            + "<text x=\"35\" y=\"11\" dy=\"0.25em\" text-anchor=\"middle\" font-family=\"monospace\" \
               font-size=\"13px\" style=\"stroke:white; stroke-width:1.0em\" >1 units</text>\n"
            + "<text x=\"35\" y=\"11\" dy=\"0.25em\" text-anchor=\"middle\" font-family=\"monospace\" \
               font-size=\"13px\" font-weight=\"lighter\" stroke=\"black\" >1 units</text>\n"
            + "<path d=\"M 10 22 h 10 v 18 h -10 l 5 -4 l -5 -4 l 5 -4 Z\" fill=\"url(#BlueWhiteBlue)\" \
               stroke=\"black\"/>\n"
            + "<text x=\"15\" y=\"31\" dy=\"0.25em\" text-anchor=\"middle\" font-family=\"monospace\" \
               font-size=\"11px\" stroke=\"#FCA100\">T</text>"
            + "<path d=\"M 30 22 h -10 v 18 h 10 l -5 -4 l 5 -4 l -5 -4 Z\" fill=\"url(#BlueWhiteBlue)\" \
               stroke=\"black\"/>\n"
            + "<text x=\"25\" y=\"31\" dy=\"0.25em\" text-anchor=\"middle\" font-family=\"monospace\" \
               font-size=\"11px\" stroke=\"black\">N</text>"
            + "<rect x=\"10\" y=\"45\" width=\"20\" height=\"10\" stroke=\"none\" fill=\"#cdcdcd\" opacity=\"0.7\" />\n"
            + "<text x=\"15\" y=\"50\" dy=\"0.25em\" text-anchor=\"middle\" font-family=\"monospace\" \
               font-size=\"11px\" stroke=\"#FF6347\">A</text>"
            + "<line x1=\"30\" y1=\"50\" x2=\"40\" y2=\"50\" stroke=\"black\" />\n"
            + "<line x1=\"40\" y1=\"45\" x2=\"40\" y2=\"55\"  style=\"stroke:black; stroke-width:3px\"/>\n"
            + "</svg>\n";
        assert_eq!(
            expected,
            String::from_utf8(render_svg(&lane_plots)).unwrap()
        );
    }

    #[test]
    fn an_svg_that_cannot_be_written_is_an_error() {
        assert_eq!(
            Err(Error::msg("Unable to open /nonexistent-dir/x.svg")),
            generate_svg(&[], "/nonexistent-dir/x.svg")
        );
    }
}
