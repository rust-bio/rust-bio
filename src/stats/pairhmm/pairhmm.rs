// Copyright 2014-2016 Johannes Köster.
// Licensed under the MIT license (http://opensource.org/licenses/MIT)
// This file may not be copied, modified, or distributed
// except according to those terms.

//! A pair Hidden Markov Model for calculating the probability that two sequences are related to
//! each other. Depending on the used parameters, this can, e.g., be used to calculate the
//! probability that a certain sequencing read comes from a given position in a reference genome.
//!
//! Time complexity: O(n * m) where `n = seq1.len()`, `m = seq2.len()` (or `m = min(seq2.len(), max_edit_dist)` with banding enabled).
//! Memory complexity: O(m) where `m = seq2.len()`.
//! Note that if the number of states weren't fixed in this implementation, we would have to include
//! these in both time and memory complexity above as an additional factor.

use crate::stats::pairhmm::forward::{Forward, SpaceEmission};
use crate::stats::pairhmm::{EmissionParameters, GapParameters, StartEndGapParameters};
use crate::stats::LogProb;

/// A pair Hidden Markov Model for comparing sequences x and y as described by
/// Durbin, R., Eddy, S., Krogh, A., & Mitchison, G. (1998). Biological Sequence Analysis.
/// Current Topics in Genome Analysis 2008. http://doi.org/10.1017/CBO9780511790492.
#[derive(Default, Clone, PartialEq, PartialOrd, Debug, Serialize, Deserialize)]
#[serde(transparent)]
pub struct PairHMM {
    forward: Forward<LogProb>,
}

// The emission parameters of `PairHMM`, as the forward algorithm reads them.
impl<E: EmissionParameters> SpaceEmission<LogProb> for E {
    #[inline]
    fn prob_emit_xy(&self, i: usize, j: usize) -> (LogProb, bool) {
        let emission = EmissionParameters::prob_emit_xy(self, i, j);
        (emission.prob(), emission.is_match())
    }

    #[inline]
    fn prob_emit_x(&self, i: usize) -> LogProb {
        EmissionParameters::prob_emit_x(self, i)
    }

    #[inline]
    fn prob_emit_y(&self, j: usize) -> LogProb {
        EmissionParameters::prob_emit_y(self, j)
    }

    #[inline]
    fn len_x(&self) -> usize {
        EmissionParameters::len_x(self)
    }

    #[inline]
    fn len_y(&self) -> usize {
        EmissionParameters::len_y(self)
    }
}

impl PairHMM {
    pub fn new<G>(gap_params: &G) -> Self
    where
        G: GapParameters,
    {
        Self {
            forward: Forward::new(gap_params),
        }
    }

    /// Calculate the probability of sequence x being related to y via any alignment.
    ///
    /// # Arguments
    ///
    /// * `gap_params` - parameters for opening or extending gaps
    /// * `emission_params` - parameters for emission
    /// * `max_edit_dist` - maximum edit distance to consider; if not `None`, perform banded alignment
    pub fn prob_related<E, A>(
        &mut self,
        emission_params: &E,
        alignment_mode: &A,
        max_edit_dist: Option<usize>,
    ) -> LogProb
    where
        E: EmissionParameters,
        A: StartEndGapParameters,
    {
        let p = self
            .forward
            .run(emission_params, alignment_mode, max_edit_dist);
        // take the minimum with 1.0, because sum of paths can exceed probability 1.0
        // especially in case of repeats
        assert!(!p.is_nan());
        if p > LogProb::ln_one() {
            LogProb::ln_one()
        } else {
            p
        }
    }
}

#[cfg(test)]
mod tests {
    use crate::stats::{pairhmm::XYEmission, LogProb, Prob};

    use super::*;

    // Single base insertion and deletion rates for R1 according to Schirmer et al.
    // BMC Bioinformatics 2016, 10.1186/s12859-016-0976-y
    static PROB_ILLUMINA_INS: Prob = Prob(2.8e-6);
    static PROB_ILLUMINA_DEL: Prob = Prob(5.1e-6);
    static PROB_ILLUMINA_SUBST: Prob = Prob(0.0021);

    fn prob_emit_x_or_y() -> LogProb {
        LogProb::from(Prob(1.0) - PROB_ILLUMINA_SUBST)
    }

    struct TestEmissionParams {
        x: &'static [u8],
        y: &'static [u8],
    }

    impl EmissionParameters for TestEmissionParams {
        fn prob_emit_xy(&self, i: usize, j: usize) -> XYEmission {
            if self.x[i] == self.y[j] {
                XYEmission::Match(LogProb::from(Prob(1.0) - PROB_ILLUMINA_SUBST))
            } else {
                XYEmission::Mismatch(LogProb::from(PROB_ILLUMINA_SUBST / Prob(3.0)))
            }
        }

        fn prob_emit_x(&self, _: usize) -> LogProb {
            prob_emit_x_or_y()
        }

        fn prob_emit_y(&self, _: usize) -> LogProb {
            prob_emit_x_or_y()
        }

        fn len_x(&self) -> usize {
            self.x.len()
        }

        fn len_y(&self) -> usize {
            self.y.len()
        }
    }

    struct TestSingleGapParams;

    impl GapParameters for TestSingleGapParams {
        fn prob_gap_x(&self) -> LogProb {
            LogProb::from(PROB_ILLUMINA_INS)
        }

        fn prob_gap_y(&self) -> LogProb {
            LogProb::from(PROB_ILLUMINA_DEL)
        }

        fn prob_gap_x_extend(&self) -> LogProb {
            LogProb::ln_zero()
        }

        fn prob_gap_y_extend(&self) -> LogProb {
            LogProb::ln_zero()
        }
    }

    impl StartEndGapParameters for TestSingleGapParams {
        fn free_start_gap_x(&self) -> bool {
            false
        }

        fn free_end_gap_x(&self) -> bool {
            false
        }
    }

    pub enum AlignmentMode {
        Global,
        Semiglobal,
    }

    impl StartEndGapParameters for AlignmentMode {
        fn free_start_gap_x(&self) -> bool {
            match self {
                AlignmentMode::Semiglobal => true,
                AlignmentMode::Global => false,
            }
        }

        fn free_end_gap_x(&self) -> bool {
            match self {
                AlignmentMode::Semiglobal => true,
                AlignmentMode::Global => false,
            }
        }
    }

    const EMIT_MATCH: LogProb = LogProb(-0.0021022080918701985);
    const EMIT_GAP_X: LogProb = LogProb(-0.0021022080918701985);
    const EMIT_GAP_Y: LogProb = LogProb(-0.0021022080918701985);
    const T_MATCH: LogProb = LogProb(-7.900_031_205_113_962e-6);
    const T_GAP_X: LogProb = LogProb(-12.785891140783116);
    const T_GAP_Y: LogProb = LogProb(-12.186270018233994);

    #[test]
    fn impossible_global_alignment() {
        let x = b"AAA";
        let y = b"A";
        let emission_params = TestEmissionParams { x, y };

        let mut pair_hmm = PairHMM::new(&TestSingleGapParams);
        let p = pair_hmm.prob_related(&emission_params, &AlignmentMode::Global, None);
        assert_eq!(p, LogProb::ln_zero());
    }

    #[test]
    fn test_interleave_gaps_y() {
        let x = b"ACGTACGTACGT";
        let y = b"AGAGAG";

        let emission_params = TestEmissionParams { x, y };

        let mut pair_hmm = PairHMM::new(&TestSingleGapParams);
        let p = pair_hmm.prob_related(&emission_params, &AlignmentMode::Global, None);

        let n_matches = 6.;
        let n_insertions = 6.;

        let p_most_likely_path = LogProb(
            *EMIT_MATCH * n_matches
                + *T_MATCH * (n_matches - n_insertions)
                + *EMIT_GAP_Y * n_insertions
                + *T_GAP_Y * n_insertions
                + (1. - *PROB_ILLUMINA_DEL).ln() * n_insertions,
        );

        let p_max = LogProb(*T_GAP_Y * n_insertions);

        assert!(*p <= 0.0);
        assert_relative_eq!(*p_most_likely_path, *p, epsilon = 0.01);
        assert_relative_eq!(*p, *p_max, epsilon = 0.1);
        assert!(*p <= *p_max);
    }

    #[test]
    fn test_interleave_gaps_x() {
        let x = b"AGAGAG";
        let y = b"ACGTACGTACGT";

        let emission_params = TestEmissionParams { x, y };

        let mut pair_hmm = PairHMM::new(&TestSingleGapParams);
        let p = pair_hmm.prob_related(&emission_params, &AlignmentMode::Global, None);

        let n_matches = 6.;
        let n_insertions = 6.;

        let p_most_likely_path = LogProb(
            *EMIT_MATCH * n_matches
                + *T_MATCH * (n_matches - n_insertions)
                + *EMIT_GAP_X * n_insertions
                + *T_GAP_X * n_insertions
                + (1. - *PROB_ILLUMINA_INS).ln() * n_insertions,
        );

        let p_max = LogProb(*T_GAP_X * n_insertions);

        assert!(*p <= 0.0);
        assert_relative_eq!(*p_most_likely_path, *p, epsilon = 0.01);
        assert_relative_eq!(*p, *p_max, epsilon = 0.1);
        assert!(*p <= *p_max);
    }

    #[test]
    fn test_same() {
        let x = b"AGCTCGATCGATCGATC";
        let y = b"AGCTCGATCGATCGATC";

        let emission_params = TestEmissionParams { x, y };

        let mut pair_hmm = PairHMM::new(&TestSingleGapParams);
        let p = pair_hmm.prob_related(&emission_params, &AlignmentMode::Global, None);
        let n = x.len() as f64;
        let p_most_likely_path = LogProb(*EMIT_MATCH * n + *T_MATCH * (n - 1.));
        let p_max = LogProb(*EMIT_MATCH * n);
        assert!(*p <= 0.0);
        assert_relative_eq!(*p_most_likely_path, *p, epsilon = 0.001);
        assert_relative_eq!(*p, *p_max, epsilon = 0.001);
        assert!(*p <= *p_max);
    }

    #[test]
    fn test_gap_x() {
        let x = b"AGCTCGATCGATCGATC";
        let y = b"AGCTCGATCTGATCGATCT";

        let emission_params = TestEmissionParams { x, y };

        let mut pair_hmm = PairHMM::new(&TestSingleGapParams);
        let p = pair_hmm.prob_related(&emission_params, &AlignmentMode::Global, None);

        let n_matches = 17.;
        let n_insertions = 2.;

        let p_most_likely_path = LogProb(
            *EMIT_MATCH * n_matches
                + *T_MATCH * (n_matches - n_insertions)
                + *EMIT_GAP_X * n_insertions
                + *T_GAP_X * n_insertions
                + (1. - *PROB_ILLUMINA_INS).ln(),
        );

        let p_max = LogProb(*T_GAP_X * 2.);

        assert!(*p <= 0.0);
        assert_relative_eq!(*p_most_likely_path, *p, epsilon = 0.01);
        assert_relative_eq!(*p, *p_max, epsilon = 0.1);
        assert!(*p <= *p_max);
    }

    #[test]
    fn test_gap_y() {
        let x = b"AGCTCGATCTGATCGATCT";
        let y = b"AGCTCGATCGATCGATC";

        let emission_params = TestEmissionParams { x, y };

        let mut pair_hmm = PairHMM::new(&TestSingleGapParams);
        let p = pair_hmm.prob_related(&emission_params, &AlignmentMode::Global, None);

        let n_matches = 17.;
        let n_deletions = 2.;

        let p_most_likely_path = LogProb(
            *EMIT_MATCH * n_matches
                + *T_MATCH * (n_matches - n_deletions)
                + *EMIT_GAP_Y * n_deletions
                + *T_GAP_Y * n_deletions
                + (1. - *PROB_ILLUMINA_DEL).ln(),
        );

        let p_max = LogProb(*T_GAP_Y * 2.);

        assert!(*p <= 0.0);
        assert_relative_eq!(*p_most_likely_path, *p, epsilon = 0.01);
        assert_relative_eq!(*p, *p_max, epsilon = 0.1);
        assert!(*p <= *p_max);
    }

    #[test]
    fn test_mismatch() {
        let x = b"AGCTCGAGCGATCGATC";
        let y = b"TGCTCGATCGATCGATC";

        let emission_params = TestEmissionParams { x, y };

        let mut pair_hmm = PairHMM::new(&TestSingleGapParams);
        let p = pair_hmm.prob_related(&emission_params, &AlignmentMode::Global, None);

        let n = x.len() as f64;
        let p_most_likely_path = LogProb(
            *EMIT_MATCH * (n - 2.) + *T_MATCH * (n - 1.) + (*PROB_ILLUMINA_SUBST / 3.).ln() * 2.,
        );
        let p_max = LogProb((*PROB_ILLUMINA_SUBST / 3.).ln() * 2.);
        assert!(*p <= 0.0);
        assert_relative_eq!(*p_most_likely_path, *p, epsilon = 1e-4);
        assert_relative_eq!(*p, *p_max, epsilon = 1e-1);
        assert!(*p <= *p_max);
    }

    #[test]
    fn test_global_exact_match_one_base_with_pruning() {
        // Global alignment of two identical bases is an exact match (edit distance 0).
        // Pruning with max_edit_dist = 0 must not turn that into an impossible alignment.
        // This fixture has one DP cell. Gap parents of that cell are the zeroed
        // origin column, so only the match path from the origin is nonzero.
        let x = b"A";
        let y = b"A";
        let emission_params = TestEmissionParams { x, y };
        let mut pair_hmm = PairHMM::new(&TestSingleGapParams);

        let p = pair_hmm.prob_related(&emission_params, &AlignmentMode::Global, None);
        let p_banded = pair_hmm.prob_related(&emission_params, &AlignmentMode::Global, Some(0));

        assert_ne!(p, LogProb::ln_zero());
        assert_ne!(p_banded, LogProb::ln_zero());
        assert_relative_eq!(*p, *p_banded, epsilon = 1e-12);
    }

    #[test]
    fn test_global_pruning_wide_limit_and_reuse() {
        let x = b"ACGT";
        let y = b"ACGT";
        let emission_params = TestEmissionParams { x, y };
        let mut pair_hmm = PairHMM::new(&TestSingleGapParams);

        let p_none = pair_hmm.prob_related(&emission_params, &AlignmentMode::Global, None);
        let p_zero = pair_hmm.prob_related(&emission_params, &AlignmentMode::Global, Some(0));
        let p_wide = pair_hmm.prob_related(&emission_params, &AlignmentMode::Global, Some(x.len()));
        let p_reuse = pair_hmm.prob_related(&emission_params, &AlignmentMode::Global, None);

        // Zero-limit banding can drop alternative gap/mismatch paths, so the
        // summed probability need not equal the unpruned result.
        assert!((*p_none).is_finite());
        assert!((*p_zero).is_finite());
        assert!(*p_zero <= *p_none + 1e-12);

        assert_relative_eq!(*p_none, *p_wide, epsilon = 1e-12);
        assert_relative_eq!(*p_none, *p_reuse, epsilon = 1e-12);
    }

    #[test]
    fn test_semiglobal_exact_match_with_pruning() {
        let x = b"ACGT";
        let y = b"ACGT";
        let emission_params = TestEmissionParams { x, y };
        let mut pair_hmm = PairHMM::new(&TestSingleGapParams);
        let p = pair_hmm.prob_related(&emission_params, &AlignmentMode::Semiglobal, None);
        let p_banded = pair_hmm.prob_related(&emission_params, &AlignmentMode::Semiglobal, Some(0));
        assert!((*p).is_finite());
        assert!((*p_banded).is_finite());
        assert!(*p_banded <= *p + 1e-12);
    }

    #[test]
    fn test_banded() {
        let x = b"GATCACAGGTCTATCACCCTATTAACCACTCACGGGAGCTCTCCATGC\
ATTTGGTATTTTCGTCTGGGGGGTATGCACGCGATAGCATTGCGAGACGCTGGAGCCGGAGCACCCTATGTCGCAGTAT\
CTGTCTTTGATTCCTGCCTCATCCTATTATTTATCGCACCTACGTTCAATATTACAGGCGAACATACTTACTAAAGTGT";

        let y = b"GGGTATGCACGCGATAGCATTGCGAGATGCTGGAGCTGGAGCACCCTATGTCGC";

        let emission_params = TestEmissionParams { x, y };

        let mut pair_hmm = PairHMM::new(&TestSingleGapParams);
        let p = pair_hmm.prob_related(&emission_params, &AlignmentMode::Semiglobal, None);

        let p_banded = pair_hmm.prob_related(&emission_params, &AlignmentMode::Semiglobal, Some(2));

        assert_relative_eq!(*p, *p_banded, epsilon = 1e-7);
    }

    /// Straightforward three-state forward algorithm in linear space (Durbin et al., 4.2) for
    /// global alignment, as an independent reference.
    fn naive_global_forward<E, G>(e: &E, g: &G) -> f64
    where
        E: EmissionParameters,
        G: GapParameters,
    {
        let (n, m) = (e.len_x(), e.len_y());
        let p = |l: LogProb| l.exp();
        let (gap_x, gap_y) = (p(g.prob_gap_x()), p(g.prob_gap_y()));
        let (ext_x, ext_y) = (p(g.prob_gap_x_extend()), p(g.prob_gap_y_extend()));
        let mut fm = vec![vec![0.0; m + 1]; n + 1];
        let mut fx = fm.clone();
        let mut fy = fm.clone();
        fm[0][0] = 1.0;
        for i in 0..=n {
            for j in 0..=m {
                if i == 0 && j == 0 {
                    continue;
                }
                if i > 0 && j > 0 {
                    fm[i][j] = p(e.prob_emit_xy(i - 1, j - 1).prob())
                        * ((1.0 - gap_x - gap_y) * fm[i - 1][j - 1]
                            + (1.0 - ext_y) * fx[i - 1][j - 1]
                            + (1.0 - ext_x) * fy[i - 1][j - 1]);
                }
                if i > 0 {
                    // x[i] emitted alone: state X, opened with prob_gap_y, extended with
                    // prob_gap_y_extend
                    fx[i][j] =
                        p(e.prob_emit_x(i - 1)) * (gap_y * fm[i - 1][j] + ext_y * fx[i - 1][j]);
                }
                if j > 0 {
                    // y[j] emitted alone: state Y, opened with prob_gap_x, extended with
                    // prob_gap_x_extend
                    fy[i][j] =
                        p(e.prob_emit_y(j - 1)) * (gap_x * fm[i][j - 1] + ext_x * fy[i][j - 1]);
                }
            }
        }
        (fm[n][m] + fx[n][m] + fy[n][m]).ln()
    }

    struct ExtendGapParams;

    impl GapParameters for ExtendGapParams {
        fn prob_gap_x(&self) -> LogProb {
            LogProb::from(Prob(1e-3))
        }

        fn prob_gap_y(&self) -> LogProb {
            LogProb::from(Prob(2e-3))
        }

        fn prob_gap_x_extend(&self) -> LogProb {
            LogProb::from(Prob(0.3))
        }

        fn prob_gap_y_extend(&self) -> LogProb {
            LogProb::from(Prob(0.4))
        }
    }

    impl StartEndGapParameters for ExtendGapParams {
        fn free_start_gap_x(&self) -> bool {
            false
        }

        fn free_end_gap_x(&self) -> bool {
            false
        }
    }

    /// A base emitted alone in y is a sequencing error, hence unlikely.
    struct ErrorEmissionParams {
        x: &'static [u8],
        y: &'static [u8],
    }

    impl EmissionParameters for ErrorEmissionParams {
        fn prob_emit_xy(&self, i: usize, j: usize) -> XYEmission {
            if self.x[i] == self.y[j] {
                XYEmission::Match(LogProb::from(Prob(1.0 - 1e-4)))
            } else {
                XYEmission::Mismatch(LogProb::from(Prob(1e-4 / 3.0)))
            }
        }

        fn prob_emit_x(&self, _: usize) -> LogProb {
            LogProb::from(Prob(0.9))
        }

        fn prob_emit_y(&self, _: usize) -> LogProb {
            LogProb::from(Prob(1e-4))
        }

        fn len_x(&self) -> usize {
            self.x.len()
        }

        fn len_y(&self) -> usize {
            self.y.len()
        }
    }

    // y carries a three base insertion relative to x
    const INSERTION_EMISSION: ErrorEmissionParams = ErrorEmissionParams {
        x: b"ACGTACGTACGT",
        y: b"ACGTAGGGCGTACGT",
    };

    /// Gap extensions must emit their bases and be closed with the complement of their own
    /// extension probability.
    #[test]
    fn test_gap_extension_matches_naive_forward() {
        let expected = naive_global_forward(&INSERTION_EMISSION, &ExtendGapParams);
        let p = PairHMM::new(&ExtendGapParams).prob_related(
            &INSERTION_EMISSION,
            &ExtendGapParams,
            None,
        );
        assert_relative_eq!(*p, expected, epsilon = 1e-3);
    }

    struct SemiglobalExtendGapParams;

    impl GapParameters for SemiglobalExtendGapParams {
        fn prob_gap_x(&self) -> LogProb {
            ExtendGapParams.prob_gap_x()
        }

        fn prob_gap_y(&self) -> LogProb {
            ExtendGapParams.prob_gap_y()
        }

        fn prob_gap_x_extend(&self) -> LogProb {
            ExtendGapParams.prob_gap_x_extend()
        }

        fn prob_gap_y_extend(&self) -> LogProb {
            ExtendGapParams.prob_gap_y_extend()
        }
    }

    impl StartEndGapParameters for SemiglobalExtendGapParams {
        fn free_start_gap_x(&self) -> bool {
            true
        }

        fn free_end_gap_x(&self) -> bool {
            true
        }
    }

    /// A band that contains every plausible alignment must not change the result: cells outside
    /// the band have to be cleared instead of keeping the values of the column before. Both
    /// cases have four edits and a band of ten.
    #[test]
    fn test_empty_y_is_zero() {
        // An empty y has no cell to visit: the probability is zero, as before
        // the band scan, instead of reading past the end of the first row.
        let emission_params = TestEmissionParams { x: b"ACGT", y: b"" };
        let mut pair_hmm = PairHMM::new(&TestSingleGapParams);
        for max_edit_dist in [None, Some(0), Some(2)] {
            for mode in [AlignmentMode::Semiglobal, AlignmentMode::Global] {
                let p = pair_hmm.prob_related(&emission_params, &mode, max_edit_dist);
                assert_eq!(p, LogProb::ln_zero());
            }
        }
    }

    #[test]
    fn test_banded_keeps_alignments_starting_late_in_x() {
        // Alignments of y starting at x[1] pass through cells inside the band, so they count
        // in the banded result too.
        let em = TestEmissionParams {
            x: b"TTG",
            y: b"TGG",
        };
        let mut pair_hmm = PairHMM::new(&TestSingleGapParams);
        let p = pair_hmm.prob_related(&em, &AlignmentMode::Semiglobal, None);
        let p_banded = pair_hmm.prob_related(&em, &AlignmentMode::Semiglobal, Some(0));
        assert_relative_eq!(*p, *p_banded, epsilon = 1e-4);
    }

    #[test]
    fn test_banded_matches_unbanded_with_gap_extension() {
        let em = ErrorEmissionParams {
            x: b"GTGGTGTGTCACTCCGGACCTAAGACGAGCACTGCGGT",
            y: b"GTGGTGTGTCACTCTCGGACCTTAAGACCGAGCACTGCGGGT",
        };
        let mut pair_hmm = PairHMM::new(&ExtendGapParams);
        let p = pair_hmm.prob_related(&em, &ExtendGapParams, None);
        let p_banded = pair_hmm.prob_related(&em, &ExtendGapParams, Some(10));
        assert_relative_eq!(*p, *p_banded, epsilon = 1e-4);

        let em = ErrorEmissionParams {
            x: b"ATTATATACTGCTACCCCCGGCAATGAGGAGGT",
            y: b"ATTATATACTGCTACCACTCGGAATGAGGACGG",
        };
        let mut pair_hmm = PairHMM::new(&SemiglobalExtendGapParams);
        let p = pair_hmm.prob_related(&em, &SemiglobalExtendGapParams, None);
        let p_banded = pair_hmm.prob_related(&em, &SemiglobalExtendGapParams, Some(10));
        assert_relative_eq!(*p, *p_banded, epsilon = 1e-4);
    }
}
