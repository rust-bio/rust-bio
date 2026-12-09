# Change Log
All notable changes to this project will be documented in this file.
This project adheres to [Semantic Versioning](http://semver.org/).


## [4.3.0](https://github.com/rust-bio/rust-bio/compare/v4.2.2...v4.3.0) (2026-12-09)


### Features

* skip ';' comment lines before the first FASTA record ([#722](https://github.com/rust-bio/rust-bio/issues/722)) ([8d25b66](https://github.com/rust-bio/rust-bio/commit/8d25b66819326467a308cf8eea3c4d5a14ccf136))


### Bug Fixes

* **gff:** percent-encode and -decode the seqid, source and type columns of GFF3 ([#708](https://github.com/rust-bio/rust-bio/issues/708)) ([1493d64](https://github.com/rust-bio/rust-bio/commit/1493d647a97ef454aa54a5d5800b1d6d4ef7586b))


### Miscellaneous

* bump MSRV to 1.88 ([#724](https://github.com/rust-bio/rust-bio/issues/724)) ([95576a7](https://github.com/rust-bio/rust-bio/commit/95576a717478c3ab6ea23cb5a1c5a7cceaf01a61))

## [4.2.2](https://github.com/rust-bio/rust-bio/compare/v4.2.1...v4.2.2) (2026-10-09)


### Bug Fixes

* change probs of leaving hop states ([#718](https://github.com/rust-bio/rust-bio/issues/718)) ([4c929f5](https://github.com/rust-bio/rust-bio/commit/4c929f5963ae97bdb84bc2ba59478189122dc108))
* do not allow free start gaps in global mode ([#717](https://github.com/rust-bio/rust-bio/issues/717)) ([9a5997b](https://github.com/rust-bio/rust-bio/commit/9a5997bd269968fe601b22a5591d0e6c31052022))

## [4.2.1](https://github.com/rust-bio/rust-bio/compare/v4.2.0...v4.2.1) (2026-10-04)


### Bug Fixes

* let every hop state return to every match state in HomopolyPairHMM ([#714](https://github.com/rust-bio/rust-bio/issues/714)) ([ceadf27](https://github.com/rust-bio/rust-bio/commit/ceadf27b5c4657aead648ca80aff706ebecbf4c3))
* sum the column ends of HomopolyPairHMM once per column in semiglobal mode ([#711](https://github.com/rust-bio/rust-bio/issues/711)) ([9ac1a66](https://github.com/rust-bio/rust-bio/commit/9ac1a665b7892921ff1a425547c126e296ef81fa))

## [4.2.0](https://github.com/rust-bio/rust-bio/compare/v4.1.0...v4.2.0) (2026-10-02)

### Features

* allow swaps and configuration of indel support in ukkonen's pattern matching algorithm; remove non-reasonable traits from the Ukkonen struct ([#692](https://github.com/rust-bio/rust-bio/issues/692)) ([cbb2fca](https://github.com/rust-bio/rust-bio/commit/cbb2fcae1f08ce6d3e8bea43c7624bf5e293c9c0))


### Bug Fixes

* critical bugs and numerical invariant violations identified via formal audit ([#697](https://github.com/rust-bio/rust-bio/issues/697)) ([2d958ac](https://github.com/rust-bio/rust-bio/commit/2d958ace7317c9295f831afa3c75e847247400b9))


### Miscellaneous

* overwrite breaking change annotation ([fae6451](https://github.com/rust-bio/rust-bio/commit/fae6451234bd32f2ebdc79c481b8190906ac81e7))

## [4.1.0](https://github.com/rust-bio/rust-bio/compare/v4.0.1...v4.1.0) (2026-10-02)


### Features

* support IUPAC ambiguity codes in HomopolyPairHMM ([#698](https://github.com/rust-bio/rust-bio/issues/698)) ([98b2ae0](https://github.com/rust-bio/rust-bio/commit/98b2ae01106bfb2b080139d68185a869290f4dbc))


### Bug Fixes

* cap ordered-float below 5.5 to preserve MSRV 1.87 ([#691](https://github.com/rust-bio/rust-bio/issues/691)) ([2278282](https://github.com/rust-bio/rust-bio/commit/227828275fed8d9c97b7ef3ac76b1d8718b9542b))
* emit bases in extended gaps and clear cells outside the band in PairHMM ([#701](https://github.com/rust-bio/rust-bio/issues/701)) ([f1d9871](https://github.com/rust-bio/rust-bio/commit/f1d98718d5fe45f6c1bcbb9452465412220d4dbb))
* initialize PairHMM origin edit distance for global banding ([#688](https://github.com/rust-bio/rust-bio/issues/688)) ([3e60e2b](https://github.com/rust-bio/rust-bio/commit/3e60e2bc5c559217422ac49fc2d234cbcdd603c3))
* open HomopolyPairHMM gaps with the probability of the sequence that has the gap ([#703](https://github.com/rust-bio/rust-bio/issues/703)) ([0462c15](https://github.com/rust-bio/rust-bio/commit/0462c15bed940c30b7ed139e3a45c75d4fd9c9b5))
* **poa:** preserve alignment across graph insertion ([#690](https://github.com/rust-bio/rust-bio/issues/690)) ([841f86f](https://github.com/rust-bio/rust-bio/commit/841f86f61525f0771aad2284ac3e9f7abae800c4))


### Dependencies

* update bit-set requirement from 0.10 to 0.11 ([#681](https://github.com/rust-bio/rust-bio/issues/681)) ([f325291](https://github.com/rust-bio/rust-bio/commit/f3252912e610f9a80793c26968eec982c2a3a70a))
* update statrs requirement from &gt;= 0.11, &lt; 0.19 to >= 0.11, < 0.20 ([#683](https://github.com/rust-bio/rust-bio/issues/683)) ([e536843](https://github.com/rust-bio/rust-bio/commit/e536843cb2053a6cfc295e567d52e05bbbffe6a6))

## [4.0.1](https://github.com/rust-bio/rust-bio/compare/v4.0.0...v4.0.1) (2026-06-29)


### Bug Fixes

* **pattern_matching:** reject 64-symbol patterns in shift_and and bndm ([#675](https://github.com/rust-bio/rust-bio/issues/675)) ([49aafac](https://github.com/rust-bio/rust-bio/commit/49aafacb55594de96ee3c1843233e341249b8c09))


### Dependencies

* update itertools requirement from &gt;=0.8, &lt;0.15 to >=0.8, <0.16 ([#676](https://github.com/rust-bio/rust-bio/issues/676)) ([1760c1d](https://github.com/rust-bio/rust-bio/commit/1760c1d86e611c2ea324fda50b7d12126de412cd))

## [4.0.0](https://github.com/rust-bio/rust-bio/compare/v3.0.0...v4.0.0) (2026-06-12)


### ⚠ BREAKING CHANGES

* Replace anyhow with typed thiserror errors ([#674](https://github.com/rust-bio/rust-bio/issues/674))
* Change Phase conversion methods to use TryFrom for better error handling ([#625](https://github.com/rust-bio/rust-bio/issues/625))
* for pairwise alignment, only apply gap_extend penalty for each extension of a gap beyond length 1, not upon gap opening ([#660](https://github.com/rust-bio/rust-bio/issues/660))

### refactor

* Change Phase conversion methods to use TryFrom for better error handling ([#625](https://github.com/rust-bio/rust-bio/issues/625)) ([c8718fc](https://github.com/rust-bio/rust-bio/commit/c8718fc87444928db55e0e1bb118c4bcd873ae8a))
* Replace anyhow with typed thiserror errors ([#674](https://github.com/rust-bio/rust-bio/issues/674)) ([ae5d31a](https://github.com/rust-bio/rust-bio/commit/ae5d31a37a83056b34af3f655ed3ec2759110070))


### Features

* **gff:** percent-encode and -decode GFF3 attributes per the spec ([#672](https://github.com/rust-bio/rust-bio/issues/672)) ([40166d6](https://github.com/rust-bio/rust-bio/commit/40166d674006c71b5205465f0f15e4a533432035))
* **rank_select:** add RankSelect::extend for appending many bits ([#671](https://github.com/rust-bio/rust-bio/issues/671)) ([3b90bb3](https://github.com/rust-bio/rust-bio/commit/3b90bb3ad607f8963dd68631d230a9c5b323200d))
* **rank_select:** add RankSelect::push for incremental construction ([#670](https://github.com/rust-bio/rust-bio/issues/670)) ([aba35b5](https://github.com/rust-bio/rust-bio/commit/aba35b5dc0c6a5a7d70616359d6370b4bcfc861b))


### Bug Fixes

* fix compiler warnings ([#661](https://github.com/rust-bio/rust-bio/issues/661)) ([8c9013a](https://github.com/rust-bio/rust-bio/commit/8c9013a1ac8794c35dd08a78fecb2cf3d19d023c))
* **fmindex:** avoid usize underflow on backward_search for lex-smallest symbol ([#663](https://github.com/rust-bio/rust-bio/issues/663)) ([79dc5d1](https://github.com/rust-bio/rust-bio/commit/79dc5d107fe6cdb1223e857f325e02af8dae72fa))
* for pairwise alignment, only apply gap_extend penalty for each extension of a gap beyond length 1, not upon gap opening ([#660](https://github.com/rust-bio/rust-bio/issues/660)) ([51e3d29](https://github.com/rust-bio/rust-bio/commit/51e3d295f9d4ffc8fbd09d2b982dde1069800b24)), closes [#656](https://github.com/rust-bio/rust-bio/issues/656)
* import RngExt so tests and benches compile with rand 0.10 ([#668](https://github.com/rust-bio/rust-bio/issues/668)) ([435d696](https://github.com/rust-bio/rust-bio/commit/435d6968f4a960ef100110f9e256dc3003bfdda8))
* **io:** reject non-IUPAC characters in FASTA/FASTQ Record::check ([#662](https://github.com/rust-bio/rust-bio/issues/662)) ([607960a](https://github.com/rust-bio/rust-bio/commit/607960a475e17cfb414a82e14252ca01caa95c78))
* **test:** import RngExt for random_range in rank_select test ([#667](https://github.com/rust-bio/rust-bio/issues/667)) ([ae8d54d](https://github.com/rust-bio/rust-bio/commit/ae8d54dfc15b0bae21d5e875b8dcb91f199fbe78))


### Miscellaneous

* add keywords and categories to Cargo.toml ([#669](https://github.com/rust-bio/rust-bio/issues/669)) ([e9f5a84](https://github.com/rust-bio/rust-bio/commit/e9f5a8454ea1133d5731f9f8ed77e3e32474635c))


### Dependencies

* update bit-set requirement from 0.8 to 0.10 ([#658](https://github.com/rust-bio/rust-bio/issues/658)) ([2996eae](https://github.com/rust-bio/rust-bio/commit/2996eae3f8264e08abab06db849e44b4611c52f5))
* update rand requirement from 0.9.0 to 0.10.1 ([#659](https://github.com/rust-bio/rust-bio/issues/659)) ([30244e2](https://github.com/rust-bio/rust-bio/commit/30244e2759ddfb3cc3287d9fa287e9b34884b2ad))

## [3.0.0](https://github.com/rust-bio/rust-bio/compare/v2.3.0...v3.0.0) (2025-09-19)


### ⚠ BREAKING CHANGES

* improved API and internals for pattern_matching::myers and add LazyMatches::dist_at() ([#640](https://github.com/rust-bio/rust-bio/issues/640))

### Features

* Added BEDPE file support ([#631](https://github.com/rust-bio/rust-bio/issues/631)) ([61adf2a](https://github.com/rust-bio/rust-bio/commit/61adf2ab2b1749804b1a475ba63214c21c9ceebf))
* improved API and internals for pattern_matching::myers and add LazyMatches::dist_at() ([#640](https://github.com/rust-bio/rust-bio/issues/640)) ([122a44d](https://github.com/rust-bio/rust-bio/commit/122a44d6b6322441d5dba4fafd4a95bc8e0c5aca))

## [2.3.0](https://github.com/rust-bio/rust-bio/compare/v2.2.0...v2.3.0) (2025-05-09)


### Features

* Add BLOSUM30 and BLOSUM45 substitution matrices ([#630](https://github.com/rust-bio/rust-bio/issues/630)) ([6188ea7](https://github.com/rust-bio/rust-bio/commit/6188ea7c061b1a590f35758669c132a63553c85d))
* POA, without saving traceback ([#620](https://github.com/rust-bio/rust-bio/issues/620)) ([ac8fd53](https://github.com/rust-bio/rust-bio/commit/ac8fd5324d2d2f700c23c8b7a3a54fd140f8ccf4))


### Dependencies

* update petgraph requirement from &gt;=0.4, &lt;0.8 to >=0.4, <0.9 ([#632](https://github.com/rust-bio/rust-bio/issues/632)) ([a22f946](https://github.com/rust-bio/rust-bio/commit/a22f94640d2763d3b7e516739d04880fec90be0d))

## [2.2.0](https://github.com/rust-bio/rust-bio/compare/v2.1.0...v2.2.0) (2025-02-26)


### Features

* FASTA/FASTQ unification ([#433](https://github.com/rust-bio/rust-bio/issues/433)) ([734d6d1](https://github.com/rust-bio/rust-bio/commit/734d6d10356a9ad222d8c29d58b8519e3d9e745d))
* position-specific scoring matrix: support inputs with ambiguous monomers in from_seqs ([#616](https://github.com/rust-bio/rust-bio/issues/616)) ([050b154](https://github.com/rust-bio/rust-bio/commit/050b15478fe54b46be8cbfc11000dfdf18d50867))
* Reverse qgrams iterator ([#521](https://github.com/rust-bio/rust-bio/issues/521)) ([46382ba](https://github.com/rust-bio/rust-bio/commit/46382ba08f78b78b7e5aacb25cf9d3132e8e108e))
* Write fasta with fix line width ([#490](https://github.com/rust-bio/rust-bio/issues/490)) ([2e66911](https://github.com/rust-bio/rust-bio/commit/2e6691182111b3f696176aed6b97fd2edb99a4dd))


### Dependencies

* update ordered-float requirement from 4.2 to 5.0 ([#623](https://github.com/rust-bio/rust-bio/issues/623)) ([8e188f5](https://github.com/rust-bio/rust-bio/commit/8e188f58c71f6c6cc38bee536b445d5a84ca1ddb))
* update thiserror requirement from 1 to 2 ([#608](https://github.com/rust-bio/rust-bio/issues/608)) ([68fd94f](https://github.com/rust-bio/rust-bio/commit/68fd94f947ac9ce73a690e18a507f54ffffcb2fe))

## [2.1.0](https://github.com/rust-bio/rust-bio/compare/v2.0.3...v2.1.0) (2025-02-24)


### Features

* Implementing From and TryInto for Phase ([#618](https://github.com/rust-bio/rust-bio/issues/618)) ([12dd1bd](https://github.com/rust-bio/rust-bio/commit/12dd1bd92e7d8a34aff43cbbffdc811e1e978dbf))


### Dependencies

* update itertools requirement from &gt;=0.8, &lt;0.14 to >=0.8, <0.15 ([#614](https://github.com/rust-bio/rust-bio/issues/614)) ([58d11cd](https://github.com/rust-bio/rust-bio/commit/58d11cd04a040699b6acebbb77d0a9bfb6cb381f))
* update petgraph requirement from &gt;=0.4, &lt;0.7 to >=0.4, <0.8 ([#615](https://github.com/rust-bio/rust-bio/issues/615)) ([a8fff8d](https://github.com/rust-bio/rust-bio/commit/a8fff8d1083017b974d2bfa48d3e68135e4bf608))
* update rand requirement from &gt;=0.7.3, &lt; 0.9 to >=0.7.3, < 0.10 ([#617](https://github.com/rust-bio/rust-bio/issues/617)) ([1ec607f](https://github.com/rust-bio/rust-bio/commit/1ec607f60ce10012f273535b8e97bb578e765d4f))
* update statrs requirement from &gt;= 0.11, &lt; 0.18 to >= 0.11, < 0.19 ([#610](https://github.com/rust-bio/rust-bio/issues/610)) ([5d90a0d](https://github.com/rust-bio/rust-bio/commit/5d90a0d701f8a07c19762442a7a87f3a8152b456))

## [2.0.3](https://github.com/rust-bio/rust-bio/compare/v2.0.2...v2.0.3) (2024-09-11)


### Dependencies

* update ndarray requirement from &gt;=0.15, &lt;0.16 to >=0.15, <0.17 ([#599](https://github.com/rust-bio/rust-bio/issues/599)) ([6f02382](https://github.com/rust-bio/rust-bio/commit/6f02382d67b7809f468b99101bd09409240edf4c))

## [2.0.2](https://github.com/rust-bio/rust-bio/compare/v2.0.1...v2.0.2) (2024-09-11)


### Bug Fixes

* POA reverse edge fix ([#575](https://github.com/rust-bio/rust-bio/issues/575)) ([a212946](https://github.com/rust-bio/rust-bio/commit/a2129464ddb3c1d1fda5b6f842174c5dff4953d2))

## [2.0.1](https://github.com/rust-bio/rust-bio/compare/v2.0.0...v2.0.1) (2024-07-22)


### Bug Fixes

* Add missing method to access phase of gff record ([#597](https://github.com/rust-bio/rust-bio/issues/597)) ([72910e8](https://github.com/rust-bio/rust-bio/commit/72910e8d537ac3f3de663aa1f22d9aae790b71eb))


### Dependencies

* update bit-set requirement from 0.5 to 0.8 ([#596](https://github.com/rust-bio/rust-bio/issues/596)) ([29a85fb](https://github.com/rust-bio/rust-bio/commit/29a85fb0110d02470cfab1766aad78dc471af2ab))
* update statrs requirement from &gt;= 0.11, &lt; 0.17 to >= 0.11, < 0.18 ([#595](https://github.com/rust-bio/rust-bio/issues/595)) ([9c352c0](https://github.com/rust-bio/rust-bio/commit/9c352c071061269224c3d8797b129ade7833fa03))
* update strum requirement from &gt;= 0.16, &lt; 0.26 to >= 0.16, < 0.27 ([#588](https://github.com/rust-bio/rust-bio/issues/588)) ([d53c9d1](https://github.com/rust-bio/rust-bio/commit/d53c9d1a930f5a39d2be8bf795768a9418de140d))

## [2.0.0](https://github.com/rust-bio/rust-bio/compare/v1.6.0...v2.0.0) (2024-07-03)


### ⚠ BREAKING CHANGES

* Refactor misleadingly named method io::gff::Record::frame to phase and improve typing ([#593](https://github.com/rust-bio/rust-bio/issues/593))

### refactor

* Refactor misleadingly named method io::gff::Record::frame to phase and improve typing ([#593](https://github.com/rust-bio/rust-bio/issues/593)) ([216d925](https://github.com/rust-bio/rust-bio/commit/216d925e323631d6c49a668460d1ca790347d4e7))


### Bug Fixes

* Fix clippy warnings ([#584](https://github.com/rust-bio/rust-bio/issues/584)) ([68791f3](https://github.com/rust-bio/rust-bio/commit/68791f3b10573b15ce066648c7c397e1700137ba))


### Dependencies

* update itertools requirement from &gt;=0.8, &lt;0.12 to >=0.8, <0.13 ([#562](https://github.com/rust-bio/rust-bio/issues/562)) ([a79e5c9](https://github.com/rust-bio/rust-bio/commit/a79e5c959d0e1234f41d1aaf19b5e6cc8d967615))
* update itertools requirement from &gt;=0.8, &lt;0.13 to >=0.8, <0.14 ([#590](https://github.com/rust-bio/rust-bio/issues/590)) ([973ac0c](https://github.com/rust-bio/rust-bio/commit/973ac0c08c9f2f910cb7d28a50142bf2d3416729))
* update multimap requirement from &gt;=0.6, &lt;0.10 to >=0.6, <0.11 ([#587](https://github.com/rust-bio/rust-bio/issues/587)) ([fe8f10c](https://github.com/rust-bio/rust-bio/commit/fe8f10c6da6f6802f15b959cb0c746b07e279da8))
* update ordered-float requirement from 3.1 to 4.2 ([#565](https://github.com/rust-bio/rust-bio/issues/565)) ([3b87ecd](https://github.com/rust-bio/rust-bio/commit/3b87ecdc8395df4ac4814cdd64a7b3952fc3eb82))
* update strum_macros requirement from &gt;= 0.16, &lt; 0.26 to >= 0.16, < 0.27 ([#586](https://github.com/rust-bio/rust-bio/issues/586)) ([9912528](https://github.com/rust-bio/rust-bio/commit/99125281548cb07fe884b5c9cc79f6a8fa1197ae))

## [1.6.0](https://www.github.com/rust-bio/rust-bio/compare/v1.5.0...v1.6.0) (2024-02-07)


### Features

* POA semi-global, local, and custom alignment ([#569](https://www.github.com/rust-bio/rust-bio/issues/569)) ([440cb1c](https://www.github.com/rust-bio/rust-bio/commit/440cb1cef04d76b779e24bc298dca206bde16d05))

## [1.5.0](https://www.github.com/rust-bio/rust-bio/compare/v1.4.0...v1.5.0) (2023-12-09)


### Features

* Add pretty output for poa ([#563](https://www.github.com/rust-bio/rust-bio/issues/563)) ([8b8eea6](https://www.github.com/rust-bio/rust-bio/commit/8b8eea659ceab06242bd437a3cfa1035e01c15fb))


### Bug Fixes

* minimum ndarray version is 0.15 ([#558](https://www.github.com/rust-bio/rust-bio/issues/558)) ([2e3aff0](https://www.github.com/rust-bio/rust-bio/commit/2e3aff0b58a4b3b3d758b50174e387fa03cffbb1))

## [1.4.0](https://www.github.com/rust-bio/rust-bio/compare/v1.3.1...v1.4.0) (2023-09-12)


### Features

* memory efficient banded poa ([#532](https://www.github.com/rust-bio/rust-bio/issues/532)) ([f03ee1c](https://www.github.com/rust-bio/rust-bio/commit/f03ee1cdf6d4a9b36f125bd72fcf5b6191324f0b))


### Bug Fixes

* include `doctests` in the test coverage of code that tarpaulin calculates ([#533](https://www.github.com/rust-bio/rust-bio/issues/533)) ([29cf0f5](https://www.github.com/rust-bio/rust-bio/commit/29cf0f59daf9377e218b62b118f209afe5fe3615))
* make dependabot commit message follow conventional commits ([#542](https://www.github.com/rust-bio/rust-bio/issues/542)) ([bb88281](https://www.github.com/rust-bio/rust-bio/commit/bb882814395a172de48f670cd316429ea2e50864))

### [1.3.1](https://www.github.com/rust-bio/rust-bio/compare/v1.3.0...v1.3.1) (2023-06-23)


### Performance Improvements

* improve alignment::distance::levenshtein and alignment::distance::bounded_levenshtein on strrings where distance is small ([#522](https://www.github.com/rust-bio/rust-bio/issues/522)) ([da7daea](https://www.github.com/rust-bio/rust-bio/commit/da7daea749bd2bbbaf892fff6f2740529ca45140))

## [1.3.0](https://www.github.com/rust-bio/rust-bio/compare/v1.2.0...v1.3.0) (2023-06-14)


### Features

* banded partial order alignments ([#488](https://www.github.com/rust-bio/rust-bio/issues/488)) ([2947a36](https://www.github.com/rust-bio/rust-bio/commit/2947a36cccf7b7ded69f33cb367f994d5e129ae4))
* Consensus sequence from partial order alignment graph ([#525](https://www.github.com/rust-bio/rust-bio/issues/525)) ([640caa0](https://www.github.com/rust-bio/rust-bio/commit/640caa03c7e5e0db36c17400ff9435836c243672))
* update to bio-types 1.0 ([#524](https://www.github.com/rust-bio/rust-bio/issues/524)) ([0ede04c](https://www.github.com/rust-bio/rust-bio/commit/0ede04c8d5843f9ca0c47ed8741e1161ea54b52a))

## [1.2.0](https://www.github.com/rust-bio/rust-bio/compare/v1.1.0...v1.2.0) (2023-06-06)


### Features

* add `pub use bio_types` to lib.rs ([#517](https://www.github.com/rust-bio/rust-bio/issues/517)) ([f1995a7](https://www.github.com/rust-bio/rust-bio/commit/f1995a7765405e4d7729c8bf0f4e96c0c66a506e)), closes [#516](https://www.github.com/rust-bio/rust-bio/issues/516)


### Bug Fixes

* edge cases on partial order alignment ([#515](https://www.github.com/rust-bio/rust-bio/issues/515)) ([0181829](https://www.github.com/rust-bio/rust-bio/commit/01818298abbfa4e8d1c298796df652bab633d917))


### Performance Improvements

* mark complement as inline ([#510](https://www.github.com/rust-bio/rust-bio/issues/510)) ([bd08234](https://www.github.com/rust-bio/rust-bio/commit/bd08234ca777c0dad8db9b0a5a16e2e4a0e9eefc))

## [1.1.0](https://www.github.com/rust-bio/rust-bio/compare/v1.0.0...v1.1.0) (2022-12-13)


### Features

* add standard derives to all public types ([#505](https://www.github.com/rust-bio/rust-bio/issues/505)) ([c08623b](https://www.github.com/rust-bio/rust-bio/commit/c08623ba1bf2a44d9293ea0c9f6f496667ffb8c6))

## [1.0.0](https://www.github.com/rust-bio/rust-bio/compare/v0.42.0...v1.0.0) (2022-09-29)


### ⚠ BREAKING CHANGES

* update to latest ordered-float (#503)

### Features

* detect nested ORFs ([#501](https://www.github.com/rust-bio/rust-bio/issues/501)) ([19b6c36](https://www.github.com/rust-bio/rust-bio/commit/19b6c36bbea910eaaa0753a37e24b1389f31f527))


### Bug Fixes

* update to latest ordered-float ([#503](https://www.github.com/rust-bio/rust-bio/issues/503)) ([63fb752](https://www.github.com/rust-bio/rust-bio/commit/63fb752616bfb02791f10779cd37bc072487923e))

## [0.42.0](https://www.github.com/rust-bio/rust-bio/compare/v0.41.0...v0.42.0) (2022-08-30)


### ⚠ BREAKING CHANGES

* Update `strum` and `ordered-float` dependencies and change From<LogProb> into TryFrom<LogProb> for NotNan<f64>. (#491)

### Features

* Update `strum` and `ordered-float` dependencies and change From<LogProb> into TryFrom<LogProb> for NotNan<f64>. ([#491](https://www.github.com/rust-bio/rust-bio/issues/491)) ([57ccf8f](https://www.github.com/rust-bio/rust-bio/commit/57ccf8ff716416f7dbcba7f42a5e4369cea2fea0))


### Miscellaneous Chores

* widen range on statrs ([#499](https://www.github.com/rust-bio/rust-bio/issues/499)) ([0ff1e70](https://www.github.com/rust-bio/rust-bio/commit/0ff1e70cf5fee09f227c89316d62653c2414a8a0))

## [0.41.0](https://www.github.com/rust-bio/rust-bio/compare/v0.40.0...v0.41.0) (2022-03-30)


### Features

* adaptive integration of density functions using a binary search approach that tries to achieve good resolution around the maximum ([#486](https://www.github.com/rust-bio/rust-bio/issues/486)) ([207b76f](https://www.github.com/rust-bio/rust-bio/commit/207b76fa9bccce4236e3cda9c10e56be7a636a61))

## [0.40.0](https://www.github.com/rust-bio/rust-bio/compare/v0.39.2...v0.40.0) (2022-02-25)

### Features

* base specific hop parameters in homopoly-pair-hmm ([#480](https://www.github.com/rust-bio/rust-bio/issues/480)) ([cf75b6c](https://www.github.com/rust-bio/rust-bio/commit/cf75b6cb5280dde52b26f95f8ec9cd37706a642d))


### Miscellaneous Chores

* release 0.40.0 ([cf8ebc3](https://www.github.com/rust-bio/rust-bio/commit/cf8ebc36f0cef5cf3900a3aebe7bca7bd2f30e78))

### [0.39.2](https://www.github.com/rust-bio/rust-bio/compare/v0.39.1...v0.39.2) (2022-02-09)


### Bug Fixes

* Make QGramIndex use less memory; fix bug; improve tests&docs ([#471](https://www.github.com/rust-bio/rust-bio/issues/471)) ([48bac1c](https://www.github.com/rust-bio/rust-bio/commit/48bac1cc9efd236b8b904997b40af1f64cd5f255))
* overflow in `qgrams` for k=32 ([#478](https://www.github.com/rust-bio/rust-bio/issues/478)) ([8048eb8](https://www.github.com/rust-bio/rust-bio/commit/8048eb8ced2087659184f70bae9e0d91690aa212))

### [0.39.1](https://www.github.com/rust-bio/rust-bio/compare/v0.39.0...v0.39.1) (2022-01-12)


### Bug Fixes

* added code to ignore commented lines in a bed file  ([#474](https://www.github.com/rust-bio/rust-bio/issues/474)) ([d17f823](https://www.github.com/rust-bio/rust-bio/commit/d17f823de1466c0fa2f21ae1dbdd1298a36744e6))

## [0.39.0](https://www.github.com/rust-bio/rust-bio/compare/v0.38.0...v0.39.0) (2021-10-20)


### Features

* Backward search api ([#457](https://www.github.com/rust-bio/rust-bio/issues/457)) ([eb9d378](https://www.github.com/rust-bio/rust-bio/commit/eb9d378c70bc43d1dcf477e48cb167802799a546))

## [0.38.0](https://www.github.com/rust-bio/rust-bio/compare/v0.37.1...v0.38.0) (2021-10-04)


### Features

* adds iupac amino acid alpha ([#444](https://www.github.com/rust-bio/rust-bio/issues/444)) ([f4b7a7c](https://www.github.com/rust-bio/rust-bio/commit/f4b7a7c23aa7e165718c77e91f62f60fc431ba2c))
* Allow to compute bayesian model via the exploration of the marginal distribution. ([#453](https://www.github.com/rust-bio/rust-bio/issues/453)) ([d09033c](https://www.github.com/rust-bio/rust-bio/commit/d09033c1f42da89514ec87bf4aba5d1614e9810d))


### Bug Fixes

* backward search yielding potentially incorrect positions on FM-Index ([#454](https://www.github.com/rust-bio/rust-bio/issues/454)) ([#455](https://www.github.com/rust-bio/rust-bio/issues/455)) ([3489e6a](https://www.github.com/rust-bio/rust-bio/commit/3489e6ab493b5191b879b4405b868a4004bbb88e))

### [0.37.1](https://www.github.com/rust-bio/rust-bio/compare/v0.37.0...v0.37.1) (2021-08-23)


### Bug Fixes

* One Simple Trick to significantly improve the speed and memory usage of Occ ([#448](https://www.github.com/rust-bio/rust-bio/issues/448)) ([9aa79cb](https://www.github.com/rust-bio/rust-bio/commit/9aa79cbb76960af47178bf0c06d8507872fbe3b0))
* sampled suffix array ([#447](https://www.github.com/rust-bio/rust-bio/issues/447)) ([00f9846](https://www.github.com/rust-bio/rust-bio/commit/00f9846ba5cb717b3e5392301029f9c46ecea527))

## [0.37.0](https://www.github.com/rust-bio/rust-bio/compare/v0.36.0...v0.37.0) (2021-07-09)


### Features

* add method to retrieve all event posteriors from Bayesian model. ([e5feda8](https://www.github.com/rust-bio/rust-bio/commit/e5feda8ad4101cb992ca4ad82f4fc96e0e1574ba))

## [0.36.0](https://www.github.com/rust-bio/rust-bio/compare/v0.35.0...v0.36.0) (2021-07-06)


### Features

* Baum-Welch algorithm for Discrete HMM ([#432](https://www.github.com/rust-bio/rust-bio/issues/432)) ([eb8b8cb](https://www.github.com/rust-bio/rust-bio/commit/eb8b8cbad0016b0ab91861cb8d33f7fb624fb157))


## [0.35.0] - 2021-07-05
- Improved buffer control in Fasta and Fastq API (@natir).
- Fixed an indexing bug in ArrayBackedIntervalTree (@wabain).
- Fixed a corner case where the FASTX parser could have looped infinitely (@morsecodist).
- Fixed compiler warnings (@fxwiegand).
- Improved documentation for FASTA index (@mbhall88).


## [0.34.0] - 2021-05-04
- Bayesian model framework now relies on Hash instead of Ord for accessing events (@johanneskoester).
- Added wavelet matrix datastructure (@Identi, @tedil).


## [0.33.0] - 2021-03-09
- Fixed a floating point error in gcn_content (@tedil).
- Improved error messages in io module (@fxwiegand).
- Better memory usage of HomopolypairHMM (@tedil).
- Improved documentation (@TianShi2001, @m0ssc0de, @dcroote).
- Support for reading compact BED files (@manzt).
- API improvements for `Alphabet` and GFF reader (@tshauck).
- Switched to thiserror for error handling (@delehef).
- Removed unsafe code (@huonw).
- Fixed overflow in ShiftAnd algorithm (@dcroote).
- Various additional test cases (@dcroote).
- Extended API for SMEM computation on FMDIndex (@Identi).
- Added a parser for Newick phylogenetic trees (@delehef).


## [0.32.0] - 2020-07-28
This release mostly comprises of the documentation improvements made
by the recent Docathon. Lots of new doctests and a bunch of time and
memory complexity annotations. Big thanks to @tedil, @dcroote,
@TomKellyGenetics, @natir, @thomasmulvaney, @mbhall88, @jafors,
@HenningTimm, @luizirber, @dlaehnemann, @johanneskoester.
Further additions in this release are:
- homopolymer-error-aware pairHMM implementation (thanks to @tedil).
- SIMD-accelerated edit distance routines (thanks to @Daniel-Liu-c0deb0t).
- BitEnc derives more traits (thanks to @FelixMoelder).
- wider pinning of some dependencies' version numbers (thanks to @pmarks).


## [0.31.0] - 2020-06-02
- Bugfix for pHMM implementation (thanks to @tedil).
- Sorted array-backed interval trees (thanks to @tedil).


### [0.30.1] - 2020-05-13
- Improved occ counting speed for FM index (thanks to @thomasmulvaney)
- Various small bug fixes and code cleanups and linter fixes.

## [0.30.0] - 2019-11-14
- Bayesian models now allow to access internals.
- Various small bug fixes.

## [0.29.0] - 2019-09-27
- Migrate error handling to the snafu crate (this is an API breaking change).
- Fix edge cases in pairwise alignment.
- Fix error in backward search if symbol isn't found.

### [0.28.1] - 2019-06-28
- Fix select in RankSelect in cases where many superblocks have the same rank.

## [0.28.0] - 2019-06-19
- Myers bit-parallel pattern matching now supports arbitrarily long patterns via bit vectors (thanks to @markschl).
- Minor documentation updates (thanks to @anders-was-here).

## [0.27.0] - 2019-05-31
- Implement sequence-read-trait for FASTQ records.
- Cleanup dependencies.

### [0.26.1] - 2019-05-10
- Fix a bug in `select_1` and `select_0` that would lead to too large answers.

## [0.26.0] - 2019-05-09
- Added a trait system for computing Bayesian statistical models.
- Added an implementation of MSA via partial order alignment.
- Performance improvements to FASTQ reader.

## [0.25.0] - 2018-12-12
- Added `FQRead` and `FARead` traits to `FastaReader` and `FastqReader` to be more flexible with input types. This allows to use readers on gzipped and on plain text input interchangeably.
- Added an implementation of Bayes Factors and evidence scoring using the method of Kass and Raftery.

## [0.24.0] - 2018-11-26
- API overhaul to become more flexible when accepting text iterators. Now, anything that iterates over something can be borrowed as u8 is allowed.
- FMIndex and FMDIndex now also allow plain owned versions of BWT, Less and Occ. This should greatly simplify their usage.
- PairHMM and LogProb implementation has seen extensive performance improvements. Among that, (a) the usage of a fast approximation of exp() as presented by [Kopczynsi 2017](https://eldorado.tu-dortmund.de/bitstream/2003/36203/1/Dissertation_Kopczynski.pdf), and (b) banding of the pairHMM matrix with a given maximum edit distance.
- All IO records now support serde.

## [0.23.0] - 2018-11-06
- Generalized Myers pattern matching algorithm to arbitrary unsigned integer types (u64, u128) (thanks to @markschl).
- Implemented optional traceback and alignment output for Myers pattern matching algorithm (thanks to @markschl).
- Use Strand type from bio-types crate in BED module (thanks to @ingolia).
- Added an IntervalTree based data structure for looking up overlaps between annotation types (thanks to @ingolia).
- Various bug fixes.

## [0.22.0] - 2018-08-01
- Added HMM implementation (thanks to @holtgrewe).
- Moved Alignment types to `bio_types` crate (thanks to @pmarks).
- Ignore comment lines in GTF/GFF files (thanks to Yasunobu Okamura).
- API usability improvements.

## [0.21.0] - 2018-06-19
- Added PSSM implementation (thanks to @hervold).

## [0.20.0] - 2018-06-01
- Refactored RankSelect API to consistently use u64.
- Use bv crate in suffix array implementation.

## [0.19.0] - 2018-05-25
- rank-0 and select-0 in RankSelect.
- use bv crate for RankSelect.

## [0.18.0] - 2018-05-04
- More flexible FASTA API.
- Fixed bug in KMP.

## [0.17.0] - 2018-02-22
- Bug fix in Ukkonen algorithm
- Convenience improvements to API

## [0.16.0] - 2018-01-05
- Pairwise alignment has been rewritten to support banded alignment and clips.
- Various minor API additions and improvements.
- Several small bug fixes.

## [0.15.0] - 2017-11-20
- Add pair hidden markov model implementation to calculate the probability of two sequences being related.
- Various minor bug fixes and usability improvements.

## [0.14.2] - 2017-08-30
- Improved numerical stability of CDF construction.
- Speed improvements to occurrence array lookups in FM-index.
- Improved GFF/GTF variant format handling.
- Improved robustness of credible interval calculating in CDF.
- Bug fixes for log probability implementation.

## [0.14.1] - 2017-06-23
### Changed
- Replace nalgebra dependency with ndarray crate.

## [0.14.0] - 2017-06-15
### Changed
- GTF/GFF reader can now handle duplicate keys.
- Updated dependencies.
- RNA alphabet.
- Improved FASTQ reader.
- Fixes in alignment algorithm.


## [0.13.0] - 2017-05-09
### Changed
- fasta::IndexedReader now also provides an iterator.
- IntervalTree provides a mutable iterator.
- Various fixes to Fasta IO.
- Fixed calculation of expected FDR.

## [0.12.0] - 2017-04-03
### Changed
- Improved distance API.
- Moved Strand into utils.
- More robust gff/gtf parsing.


## [0.11.0] - 2017-02-16
### Changed
- Improved IntervalTree API.
- Updated dependencies.
- Speed improvements in alignment module.
- Improved test coverage.
- Speed improvements in fmindex module.

## [0.10.0] - 2016-11-02
### Added
- An interval tree implementation.
- Initial utilities for bayesian statistics.
### Changed
- Various small improvements to log-space probability API.

## [0.9.0] - 2016-08-18
### Added
- Implementation of discrete probability distributions via cumulative distribution functions.
### Changed
- Log-space probabilities have been refactored into newtypes.
- Performance improvements for FMIndex implementation.
- Improved documentation.

## [0.8.0] - 2016-07-20
### Changed
- Writers in the io module no longer take ownership of the given record.
- Various cosmetic changes.

## [0.7.0] - 2016-07-06
### Changed
- Reverse complement API has been refactored into plain functions.
- Reverse complement now supports the whole IUPAC alphabet.
- Various algorithms take now IntoTextIterator instead of only slices.
- Fasta reader and writer treat sequence names as strings.
- Refactoring of suffix array + fmindex API to provide more flexibility.

## [0.6.0] - 2016-05-09
### Changed
- Type aliases for various text representations.
- Pattern matching algorithms take both iterators and slices where possible.
- logprobs::cumsum has been refactored to return an iterator.
- support for subtraction of logprobs.

## [0.5.0] - 2016-02-24
### Added
- Support for [serde](https://github.com/serde-rs/serde) serialization when used in combination with rust nightly (@dikaiosune).
