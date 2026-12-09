// Copyright 2014-2016 Johannes Köster.
// Licensed under the MIT license (http://opensource.org/licenses/MIT)
// This file may not be copied, modified, or distributed
// except according to those terms.

//! The forward algorithm shared by [`PairHMM`](super::PairHMM) (log space) and
//! [`LinearPairHMM`](super::LinearPairHMM) (linear space).
//!
//! The recursion, the band and the alignment mode are handled once, in [`Forward::run`]. What
//! differs between the two spaces is how the probabilities of a cell are combined, which
//! [`ProbSpace`] provides. The order of the operations inside each of its methods determines
//! the rounding of the result, so it should not be reassociated. Each space gets its own
//! monomorphized copy of the loop.

use std::cmp;
use std::mem;

use crate::stats::pairhmm::band::BandScan;
use crate::stats::pairhmm::{GapParameters, StartEndGapParameters};
use crate::stats::LogProb;

/// How probabilities are represented and combined in the forward algorithm.
pub(crate) trait ProbSpace: Copy {
    /// Number of values recorded per column by [`ProbSpace::push_column_end`].
    const COLUMN_ENDS: usize;

    /// Probability zero.
    fn zero() -> Self;

    /// Probability one.
    fn one() -> Self;

    /// Convert a log probability.
    fn from_log(p: LogProb) -> Self;

    /// Probability of an alignment starting at this column, added to `p`.
    fn add_start(p: Self, start: Self) -> Self;

    /// Match or mismatch state: emission of `x[i]` and `y[j]` times the sum over the states
    /// it can come from, each weighted with the probability of the transition.
    fn match_cell(
        emit: Self,
        no_gap: Self,
        m: Self,
        no_gap_y_extend: Self,
        x: Self,
        no_gap_x_extend: Self,
        y: Self,
    ) -> Self;

    /// Gap state: emission of a single base times the probability of opening the gap.
    fn gap_open(emit: Self, open: Self, m: Self) -> Self;

    /// Gap state: emission of a single base times the probability of opening or extending
    /// the gap.
    fn gap_open_or_extend(emit: Self, open: Self, m: Self, extend: Self, g: Self) -> Self;

    /// Record the probabilities of the alignments ending in this column (free end gap in x).
    fn push_column_end(cols: &mut Vec<Self>, m: Self, x: Self, y: Self);

    /// Sum of the recorded column ends.
    fn sum_column_ends(cols: &[Self]) -> Self;

    /// Probability of the alignments ending in the last cell.
    fn sum_last_cell(m: Self, x: Self, y: Self) -> Self;
}

/// Fast approximation of sum over the three given probabilities. If the largest is sufficiently
/// large compared to the others, we just return that instead of computing the full (expensive)
/// sum.
#[inline]
fn ln_sum3_exp_approx(mut p0: LogProb, mut p1: LogProb, mut p2: LogProb) -> LogProb {
    if p1 < p2 {
        mem::swap(&mut p1, &mut p2);
    }
    if p1 > p0 {
        mem::swap(&mut p1, &mut p0);
    }
    if *(p0 - p1) > 10.0 {
        // if p0 is strong enough compared to second, just return the maximum
        p0
    } else {
        // calculate accurate sum (slower)
        LogProb::ln_sum_exp(&[p0, p1, p2])
    }
}

impl ProbSpace for LogProb {
    const COLUMN_ENDS: usize = 3;

    #[inline]
    fn zero() -> Self {
        LogProb::ln_zero()
    }

    #[inline]
    fn one() -> Self {
        LogProb::ln_one()
    }

    #[inline]
    fn from_log(p: LogProb) -> Self {
        p
    }

    #[inline]
    fn add_start(p: Self, start: Self) -> Self {
        p.ln_add_exp(start)
    }

    #[inline]
    fn match_cell(
        emit: Self,
        no_gap: Self,
        m: Self,
        no_gap_y_extend: Self,
        x: Self,
        no_gap_x_extend: Self,
        y: Self,
    ) -> Self {
        emit + ln_sum3_exp_approx(no_gap + m, no_gap_y_extend + x, no_gap_x_extend + y)
    }

    #[inline]
    fn gap_open(emit: Self, open: Self, m: Self) -> Self {
        emit + (open + m)
    }

    #[inline]
    fn gap_open_or_extend(emit: Self, open: Self, m: Self, extend: Self, g: Self) -> Self {
        // the base is emitted just like when opening the gap
        (emit + (open + m)).ln_add_exp(emit + extend + g)
    }

    #[inline]
    fn push_column_end(cols: &mut Vec<Self>, m: Self, x: Self, y: Self) {
        // All of them go into one array, which is summed in the end. This is also good for
        // numerical stability.
        cols.push(m);
        cols.push(x);
        // TODO check removing this (we don't want open gaps in x):
        cols.push(y);
    }

    #[inline]
    fn sum_column_ends(cols: &[Self]) -> Self {
        LogProb::ln_sum_exp(cols)
    }

    #[inline]
    fn sum_last_cell(m: Self, x: Self, y: Self) -> Self {
        LogProb::ln_sum_exp(&[m, x, y])
    }
}

impl ProbSpace for f64 {
    const COLUMN_ENDS: usize = 1;

    #[inline]
    fn zero() -> Self {
        0.0
    }

    #[inline]
    fn one() -> Self {
        1.0
    }

    #[inline]
    fn from_log(p: LogProb) -> Self {
        p.exp()
    }

    #[inline]
    fn add_start(p: Self, start: Self) -> Self {
        p + start
    }

    #[inline]
    fn match_cell(
        emit: Self,
        no_gap: Self,
        m: Self,
        no_gap_y_extend: Self,
        x: Self,
        no_gap_x_extend: Self,
        y: Self,
    ) -> Self {
        emit * (no_gap * m + no_gap_y_extend * x + no_gap_x_extend * y)
    }

    #[inline]
    fn gap_open(emit: Self, open: Self, m: Self) -> Self {
        open * m * emit
    }

    #[inline]
    fn gap_open_or_extend(emit: Self, open: Self, m: Self, extend: Self, g: Self) -> Self {
        (open * m + extend * g) * emit
    }

    #[inline]
    fn push_column_end(cols: &mut Vec<Self>, m: Self, x: Self, y: Self) {
        cols.push(m + x + y);
    }

    #[inline]
    fn sum_column_ends(cols: &[Self]) -> Self {
        cols.iter().sum::<f64>()
    }

    #[inline]
    fn sum_last_cell(m: Self, x: Self, y: Self) -> Self {
        m + x + y
    }
}

/// Emission probabilities in the space `P`.
pub(crate) trait SpaceEmission<P> {
    /// Probability of emitting `x[i]` and `y[j]` together, and whether this is a match.
    fn prob_emit_xy(&self, i: usize, j: usize) -> (P, bool);

    /// Probability of emitting `x[i]` alone.
    fn prob_emit_x(&self, i: usize) -> P;

    /// Probability of emitting `y[j]` alone.
    fn prob_emit_y(&self, j: usize) -> P;

    fn len_x(&self) -> usize;

    fn len_y(&self) -> usize;
}

#[derive(Default, Clone, PartialEq, PartialOrd, Debug, Serialize, Deserialize)]
struct GapParamCache<P> {
    prob_no_gap: P,
    prob_no_gap_x_extend: P,
    prob_no_gap_y_extend: P,
    prob_gap_x: P,
    prob_gap_y: P,
    prob_gap_x_extend: P,
    prob_gap_y_extend: P,
    do_gap_x_extend: bool,
    do_gap_y_extend: bool,
}

/// State of the forward algorithm: two alternating columns of the three state matrices,
/// indexed by position in y + 1, and the gap parameters.
#[derive(Default, Clone, PartialEq, PartialOrd, Debug, Serialize, Deserialize)]
pub(crate) struct Forward<P> {
    // state M (match or mismatch), X (x[i] emitted alone) and Y (y[j] emitted alone)
    fm: [Vec<P>; 2],
    fx: [Vec<P>; 2],
    fy: [Vec<P>; 2],
    min_edit_dist: [Vec<usize>; 2],
    // which cells of the two columns have been written; every other cell holds probability
    // zero and an infinite edit distance
    scan: BandScan,
    // probabilities of the alignments ending in each column (free end gap in x)
    prob_cols: Vec<P>,
    gap_params: GapParamCache<P>,
}

impl<P: ProbSpace> Forward<P> {
    pub(crate) fn new<G>(gap_params: &G) -> Self
    where
        G: GapParameters,
    {
        let gap_params = GapParamCache {
            prob_no_gap: P::from_log(
                gap_params
                    .prob_gap_x()
                    .ln_add_exp(gap_params.prob_gap_y())
                    .ln_one_minus_exp(),
            ),
            prob_no_gap_x_extend: P::from_log(gap_params.prob_gap_x_extend().ln_one_minus_exp()),
            prob_no_gap_y_extend: P::from_log(gap_params.prob_gap_y_extend().ln_one_minus_exp()),
            prob_gap_x: P::from_log(gap_params.prob_gap_x()),
            prob_gap_y: P::from_log(gap_params.prob_gap_y()),
            prob_gap_x_extend: P::from_log(gap_params.prob_gap_x_extend()),
            prob_gap_y_extend: P::from_log(gap_params.prob_gap_y_extend()),
            do_gap_y_extend: gap_params.prob_gap_y_extend() != LogProb::ln_zero(),
            do_gap_x_extend: gap_params.prob_gap_x_extend() != LogProb::ln_zero(),
        };
        Self {
            fm: [Vec::new(), Vec::new()],
            fx: [Vec::new(), Vec::new()],
            fy: [Vec::new(), Vec::new()],
            min_edit_dist: [Vec::new(), Vec::new()],
            scan: BandScan::default(),
            prob_cols: Vec::new(),
            gap_params,
        }
    }

    /// Sum of the probabilities of all alignments of x and y, before any clamping.
    pub(crate) fn run<E, A>(
        &mut self,
        emission_params: &E,
        alignment_mode: &A,
        max_edit_dist: Option<usize>,
    ) -> P
    where
        E: SpaceEmission<P>,
        A: StartEndGapParameters,
    {
        let len_x = emission_params.len_x();
        let len_y = emission_params.len_y();

        for k in 0..2 {
            self.fm[k].clear();
            self.fx[k].clear();
            self.fy[k].clear();
            self.min_edit_dist[k].clear();
            self.fm[k].resize(len_y + 1, P::zero());
            self.fx[k].resize(len_y + 1, P::zero());
            self.fy[k].resize(len_y + 1, P::zero());
            self.min_edit_dist[k].resize(len_y + 1, usize::MAX);
        }
        self.prob_cols.clear();
        if alignment_mode.free_end_gap_x() {
            self.prob_cols.reserve(len_x * P::COLUMN_ENDS);
        }

        let mut prev = 0;
        let mut curr = 1;
        self.scan.reset();
        self.fm[prev][0] = P::one();
        // Origin cell: no bases consumed. Global alignment with banding
        // needs this; otherwise every neighbor is usize::MAX and the first
        // cell is skipped. Semiglobal also refreshes [prev][0] below.
        self.min_edit_dist[prev][0] = 0;

        // iterate over x
        for i in 0..len_x {
            // Clear what this column buffer holds from two columns ago, so that every cell
            // outside of the ranges written below is empty.
            for &(a, b) in self.scan.stale(curr) {
                self.fm[curr][a..=b].fill(P::zero());
                self.fx[curr][a..=b].fill(P::zero());
                self.fy[curr][a..=b].fill(P::zero());
                self.min_edit_dist[curr][a..=b].fill(usize::MAX);
            }
            self.fm[curr][0] = P::zero();
            self.min_edit_dist[curr][0] = usize::MAX;

            // allow alignment to start from offset in x (if prob_start_gap_x is set accordingly)
            self.fm[prev][0] = P::add_start(
                self.fm[prev][0],
                P::from_log(alignment_mode.prob_start_gap_x(i)),
            );
            if alignment_mode.free_start_gap_x() {
                self.min_edit_dist[prev][0] = 0;
            }

            let prob_emit_x = emission_params.prob_emit_x(i);

            // See `BandScan`: only the cells that can be inside the band are examined.
            self.scan
                .begin_column(curr, prev, len_y, self.min_edit_dist[prev][0] != usize::MAX);
            let mut inside = false;
            while let Some(j_) = self.scan.next_cell(inside) {
                let j = j_ - 1;

                let min_edit_dist_topleft = self.min_edit_dist[prev][j];
                let min_edit_dist_top = self.min_edit_dist[curr][j];
                let min_edit_dist_left = self.min_edit_dist[prev][j_];

                inside = match max_edit_dist {
                    Some(max_edit_dist) => {
                        cmp::min(
                            min_edit_dist_topleft,
                            cmp::min(min_edit_dist_top, min_edit_dist_left),
                        ) <= max_edit_dist
                    }
                    None => true,
                };
                if !inside {
                    continue;
                }

                let gap_params = &self.gap_params;

                // match or mismatch, coming from M, X (extended with prob_gap_y_extend) or Y
                // (extended with prob_gap_x_extend)
                let (emit_xy, is_match) = emission_params.prob_emit_xy(i, j);
                let prob_match_mismatch = P::match_cell(
                    emit_xy,
                    gap_params.prob_no_gap,
                    self.fm[prev][j],
                    gap_params.prob_no_gap_y_extend,
                    self.fx[prev][j],
                    gap_params.prob_no_gap_x_extend,
                    self.fy[prev][j],
                );

                // gap in y: x[i] emitted alone, opened or extended
                let prob_gap_y = if gap_params.do_gap_y_extend {
                    P::gap_open_or_extend(
                        prob_emit_x,
                        gap_params.prob_gap_y,
                        self.fm[prev][j_],
                        gap_params.prob_gap_y_extend,
                        self.fx[prev][j_],
                    )
                } else {
                    P::gap_open(prob_emit_x, gap_params.prob_gap_y, self.fm[prev][j_])
                };

                // gap in x: y[j] emitted alone, opened or extended
                let prob_emit_y = emission_params.prob_emit_y(j);
                let prob_gap_x = if gap_params.do_gap_x_extend {
                    P::gap_open_or_extend(
                        prob_emit_y,
                        gap_params.prob_gap_x,
                        self.fm[curr][j],
                        gap_params.prob_gap_x_extend,
                        self.fy[curr][j],
                    )
                } else {
                    P::gap_open(prob_emit_y, gap_params.prob_gap_x, self.fm[curr][j])
                };

                self.fm[curr][j_] = prob_match_mismatch;
                self.fx[curr][j_] = prob_gap_y;
                self.fy[curr][j_] = prob_gap_x;
                if max_edit_dist.is_some() {
                    // minimal number of edits
                    self.min_edit_dist[curr][j_] = cmp::min(
                        if is_match {
                            // a match, so nothing changes
                            min_edit_dist_topleft
                        } else {
                            // one new mismatch
                            min_edit_dist_topleft.saturating_add(1)
                        },
                        cmp::min(
                            // gap in y
                            min_edit_dist_left.saturating_add(1),
                            // gap in x
                            min_edit_dist_top.saturating_add(1),
                        ),
                    );
                }
                self.scan.mark(curr, j_);
            }

            if alignment_mode.free_end_gap_x() {
                P::push_column_end(
                    &mut self.prob_cols,
                    self.fm[curr][len_y],
                    self.fx[curr][len_y],
                    self.fy[curr][len_y],
                );
            }
            // next column
            mem::swap(&mut curr, &mut prev);
        }

        if alignment_mode.free_end_gap_x() {
            P::sum_column_ends(&self.prob_cols)
        } else {
            P::sum_last_cell(
                self.fm[prev][len_y],
                self.fx[prev][len_y],
                self.fy[prev][len_y],
            )
        }
    }
}
