// Copyright 2014-2016 Johannes Köster.
// Licensed under the MIT license (http://opensource.org/licenses/MIT)
// This file may not be copied, modified, or distributed
// except according to those terms.

//! Various useful data structures.

//! # Serializing data structures
//!
//! Most of the owned indexes and containers in this module implement Serde
//! traits. The serialized value includes the fields of its component data
//! structures, but not data supplied only to a constructor or query.
//!
//! | Structure | Component data in the serialized value |
//! | --- | --- |
//! | [FM-index](fmindex::FMIndex), [FMD-index](fmindex::FMDIndex), [sampled suffix array](suffix_array::SampledSuffixArray) | Each includes its BWT, cumulative counts (`Less`), and sampled occurrence table (`Occ`). Serializing two of them independently stores those tables twice. Use owned component types when deserializing. |
//! | [Occurrence table](bwt::Occ) | Stores sampled counts and their sampling interval. Lookups also need the matching BWT. |
//! | [Q-gram index](qgram_index::QGramIndex) | Includes the alphabet's rank transform and the position tables. No separate alphabet is needed to query the restored index. |
//! | [Wavelet matrix](wavelet_matrix::WaveletMatrix), [rank/select](rank_select::RankSelect) | A wavelet matrix includes its rank/select levels. Each level stores its bit vector and rank samples. |
//! | [Annotation map](annot_map::AnnotMap), [interval tree](interval_tree::IntervalTree), [array-backed interval tree](interval_tree::ArrayBackedIntervalTree) | An annotation map includes its interval trees. Trees include stored intervals and payloads. Use serializable endpoint, reference ID, and payload types. |
//! | [Bit encoding](bitenc::BitEnc), [Fenwick tree](bit_tree::FenwickTree), [small integers](smallints::SmallInts) | The encoded values or tree are stored with the structure. Generic element types must support the serialization format. |
//! | [Interpolation table](interpolation_table::InterpolationTable) | Serialization requires the function type to implement Serde traits. For an ordinary closure, keep the table bounds and precision and rebuild the table with the original function. |
//!
//! The [FM-index example](fmindex) demonstrates
//! restoring a borrowed index using owned components, then using a suffix
//! array to find the positions of matches. The same Serde calls work for the
//! other owned containers.
//!
//! ```
//! use bio::alphabets::dna;
//! use bio::data_structures::annot_map::AnnotMap;
//! use bio::data_structures::bit_tree::MaxBitTree;
//! use bio::data_structures::bitenc::BitEnc;
//! use bio::data_structures::bwt::{bwt, less, BWT, Less, Occ};
//! use bio::data_structures::fmindex::{FMDIndex, FMIndex};
//! use bio::data_structures::interval_tree::{ArrayBackedIntervalTree, IntervalTree};
//! use bio::data_structures::qgram_index::QGramIndex;
//! use bio::data_structures::rank_select::RankSelect;
//! use bio::data_structures::smallints::SmallInts;
//! use bio::data_structures::suffix_array::{suffix_array, SampledSuffixArray, SuffixArray};
//! use bio::data_structures::wavelet_matrix::WaveletMatrix;
//! use bio_types::annot::contig::Contig;
//! use bio_types::strand::ReqStrand;
//! use bv::BitVec;
//! use serde::de::DeserializeOwned;
//! use serde::Serialize;
//! use std::fmt::Debug;
//!
//! fn check_round_trip<T: Serialize + DeserializeOwned + PartialEq + Debug>(value: T) {
//!     let json = serde_json::to_string(&value).expect("serialize");
//!     let restored: T = serde_json::from_str(&json).expect("deserialize");
//!     assert_eq!(restored, value);
//! }
//!
//! let alphabet = dna::n_alphabet();
//! let text = b"ACGT$ACGT$"; // ACGT followed by its reverse complement.
//! let suffixes = suffix_array(text);
//! let transformed = bwt(text, &suffixes);
//! let cumulative = less(&transformed, &alphabet);
//! let counts = Occ::new(&transformed, 3, &alphabet);
//! let sampled = suffixes.sample(text, &transformed, &cumulative, &counts, 2);
//! let json = serde_json::to_string(&sampled).expect("serialize sampled suffixes");
//! let restored: SampledSuffixArray<BWT, Less, Occ> = serde_json::from_str(&json)
//!     .expect("deserialize sampled suffixes");
//! assert_eq!(restored.get(1), suffixes.get(1));
//! check_round_trip(FMDIndex::from(FMIndex::new(
//!     transformed.clone(), cumulative.clone(), counts.clone(),
//! )));
//! check_round_trip((transformed, cumulative, counts));
//! check_round_trip(suffixes);
//! check_round_trip(QGramIndex::new(2, b"ACGTACGT", &alphabet));
//! check_round_trip(WaveletMatrix::new(b"ACGTACGT$"));
//! check_round_trip(RankSelect::new(BitVec::new_fill(true, 4), 1));
//!
//! let mut intervals = IntervalTree::new();
//! intervals.insert(2..5, "feature".to_string());
//! check_round_trip(intervals);
//! let mut array_tree = ArrayBackedIntervalTree::new();
//! array_tree.insert(2..5, "feature".to_string());
//! array_tree.index();
//! check_round_trip(array_tree);
//! let mut annotations = AnnotMap::new();
//! let location = Contig::new("chr1".to_string(), 2, 3, ReqStrand::Forward);
//! annotations.insert_at("feature".to_string(), &location);
//! check_round_trip(annotations);
//!
//! let mut encoded = BitEnc::new(3);
//! encoded.push(5);
//! check_round_trip(encoded);
//! let mut fenwick = MaxBitTree::new(4);
//! fenwick.set(0, 2u32);
//! check_round_trip(fenwick);
//! let mut integers = SmallInts::<u8, u32>::new();
//! integers.push(1000);
//! check_round_trip(integers);
//! ```
//!
pub mod annot_map;
pub mod bit_tree;
pub mod bitenc;
pub mod bwt;
pub mod fmindex;
pub mod interpolation_table;
pub mod interval_tree;
pub mod qgram_index;
pub mod rank_select;
pub mod smallints;
pub mod suffix_array;
pub mod wavelet_matrix;
