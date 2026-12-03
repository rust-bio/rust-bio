use crate::stats::LogProb;

pub mod evidence {
    /// Scale of evidence as defined by
    /// [Kass and Raftery 1995](http://www.andrew.cmu.edu/user/kk3n/simplicity/KassRaftery1995.pdf).
    #[derive(
        Display,
        Debug,
        Clone,
        Copy,
        PartialEq,
        Eq,
        PartialOrd,
        Ord,
        Serialize,
        Deserialize,
        EnumString,
        EnumIter,
        IntoStaticStr,
        EnumVariantNames,
    )]
    pub enum KassRaftery {
        #[strum(serialize = "none")]
        None,
        #[strum(serialize = "barely")]
        Barely,
        #[strum(serialize = "positive")]
        Positive,
        #[strum(serialize = "strong")]
        Strong,
        #[strum(serialize = "very-strong")]
        VeryStrong,
    }
}

custom_derive! {
    /// A Bayes factor represented as a linear ratio.
    ///
    /// The ratio can overflow to infinity or underflow to zero. Use
    /// [`LogBayesFactor`] to retain the logarithm without exponentiating.
    #[derive(NewtypeFrom, NewtypeDeref, NewtypeAdd(*), NewtypeSub(*), Default, Copy, Clone, PartialEq, PartialOrd, Debug)]
    pub struct BayesFactor(pub f64);
}

impl BayesFactor {
    /// Calculate Bayes factor from given probabilities.
    pub fn new(a: LogProb, b: LogProb) -> Self {
        LogBayesFactor::new(a, b).into()
    }

    /// Calculate strength of evidence as defined by
    /// [Kass and Raftery 1995](http://www.andrew.cmu.edu/user/kk3n/simplicity/KassRaftery1995.pdf).
    pub fn evidence_kass_raftery(&self) -> evidence::KassRaftery {
        classify_evidence(**self, [1.0, 3.0, 20.0, 150.0])
    }
}

/// A Bayes factor represented by its natural logarithm.
///
/// The log representation preserves finite values when the corresponding
/// ratio is too large or too small for an `f64`.
#[derive(Default, Copy, Clone, PartialEq, PartialOrd, Debug)]
pub struct LogBayesFactor(pub f64);

impl LogBayesFactor {
    /// Calculate the log Bayes factor of `a` versus `b`.
    pub fn new(a: LogProb, b: LogProb) -> Self {
        Self(*(a - b))
    }

    /// Calculate the strength of evidence on the Kass and Raftery scale.
    pub fn evidence_kass_raftery(&self) -> evidence::KassRaftery {
        classify_evidence(self.0, [0.0, 3.0_f64.ln(), 20.0_f64.ln(), 150.0_f64.ln()])
    }
}

impl From<LogBayesFactor> for BayesFactor {
    /// Convert to the ratio, which may overflow to infinity or underflow to zero.
    fn from(log_factor: LogBayesFactor) -> Self {
        BayesFactor(log_factor.0.exp())
    }
}

fn classify_evidence(value: f64, thresholds: [f64; 4]) -> evidence::KassRaftery {
    if value.is_nan() || value <= thresholds[0] {
        evidence::KassRaftery::None
    } else if value <= thresholds[1] {
        evidence::KassRaftery::Barely
    } else if value <= thresholds[2] {
        evidence::KassRaftery::Positive
    } else if value <= thresholds[3] {
        evidence::KassRaftery::Strong
    } else {
        evidence::KassRaftery::VeryStrong
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_bayes_factor() {
        let bf = BayesFactor::new(LogProb(0.5_f64.ln()), LogProb(0.1_f64.ln()));
        assert_relative_eq!(*bf, 5.0, epsilon = 1e-9);
        assert_eq!(bf.evidence_kass_raftery(), evidence::KassRaftery::Positive);
    }

    #[test]
    fn test_log_bayes_factor_extreme_ratios() {
        let strong = LogBayesFactor::new(LogProb(-5.0), LogProb(-1005.0));
        assert_eq!(strong.0, 1000.0);
        assert_eq!(
            strong.evidence_kass_raftery(),
            evidence::KassRaftery::VeryStrong
        );
        assert_eq!(BayesFactor::from(strong).0, f64::INFINITY);

        let weak = LogBayesFactor::new(LogProb(-1005.0), LogProb(-5.0));
        assert_eq!(weak.0, -1000.0);
        assert_eq!(weak.evidence_kass_raftery(), evidence::KassRaftery::None);
        assert_eq!(BayesFactor::from(weak).0, 0.0);
    }

    #[test]
    fn test_log_bayes_factor_evidence_boundaries() {
        for ratio in [1.0_f64, 3.0, 20.0, 150.0, 200.0, f64::NAN] {
            assert_eq!(
                LogBayesFactor(ratio.ln()).evidence_kass_raftery(),
                BayesFactor(ratio).evidence_kass_raftery(),
            );
        }
        let barely = LogBayesFactor::new(LogProb(2.0_f64.ln()), LogProb(0.0));
        assert_eq!(
            barely.evidence_kass_raftery(),
            evidence::KassRaftery::Barely
        );
        let strong = LogBayesFactor::new(LogProb(30.0_f64.ln()), LogProb(0.0));
        assert_eq!(
            strong.evidence_kass_raftery(),
            evidence::KassRaftery::Strong
        );

        let moderate = LogBayesFactor::new(LogProb(0.5_f64.ln()), LogProb(0.1_f64.ln()));
        assert_relative_eq!(BayesFactor::from(moderate).0, 5.0, epsilon = 1e-9);
    }

    #[test]
    fn test_bayes_factor_nan() {
        let bf = BayesFactor(f64::NAN);
        assert_eq!(bf.evidence_kass_raftery(), evidence::KassRaftery::None);
    }
}
