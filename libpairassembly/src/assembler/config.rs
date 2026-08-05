//! Top-level assembler configuration and orchestration types.

use std::marker::PhantomData;

use crate::{
    Error, OverlapParams, OverlapValidator, Result, correct::CorrectionParams,
    errors::ValidationError, merge::MergeParams, overlap::AssemblyScratch, read::OwnedSequenceRead,
};

use super::{PairInput, PairReady, ProcessIter, SeqRecordView, context::PairContext};

/// Top-level assembler configuration.
///
/// This bundles stage-specific settings in one place so callers can configure and reuse an
/// [`Assembler`] across many pairs.
#[derive(Debug, Clone, Default)]
pub struct AssemblerConfig {
    pub overlap: OverlapParams,
    pub validator: OverlapValidator,
    pub merge: MergeParams,
    pub correction: CorrectionParams,
}

impl AssemblerConfig {
    #[inline]
    pub(crate) fn overlap_params(&self) -> &OverlapParams {
        &self.overlap
    }

    #[inline]
    pub(crate) fn validator(&self) -> &OverlapValidator {
        &self.validator
    }

    #[inline]
    pub(crate) fn correction_params(&self) -> CorrectionParams {
        self.correction
    }

    #[inline]
    pub(crate) fn merge_params(&self) -> MergeParams {
        self.merge
    }
}

/// Top-level API object for pair assembly orchestration.
///
/// `Assembler` owns reusable per-worker scratch buffers and is intended to be reused mutably across
/// many input pairs.
#[derive(Debug)]
pub struct Assembler {
    config: AssemblerConfig,
    scratch: AssemblyScratch,
}

impl Assembler {
    /// Start building a configured [`Assembler`].
    #[must_use]
    pub fn builder() -> AssemblerBuilder {
        AssemblerBuilder::default()
    }

    /// Build an assembler worker from an immutable configuration.
    #[must_use]
    pub fn from_config(config: AssemblerConfig) -> Self {
        Self {
            config,
            scratch: AssemblyScratch::default(),
        }
    }

    /// Borrow the active configuration.
    #[must_use]
    pub fn config(&self) -> &AssemblerConfig {
        &self.config
    }

    /// Process a single paired input record to a corrected merged read when an overlap is found.
    ///
    /// This convenience method runs the canonical checked path:
    /// `find_overlap -> validate -> merge -> correct`.
    ///
    /// ```rust
    /// use libpairassembly::prelude::*;
    ///
    /// # fn main() -> libpairassembly::Result<()> {
    /// let pair = PairInput::new(
    ///     SequenceRead::try_new(
    ///         "read-1",
    ///         "ACGTTGCAGTACGATCGTACGGAATTCGCCGATGACTGACCTAGGTCAGTACGATC",
    ///         "IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII",
    ///     )?,
    ///     SequenceRead::try_new(
    ///         "read-1",
    ///         "GATCGTACTGACCTAGGTCAGTCATCGGCGAATTCCGTACGATCGTACTGCAACGT",
    ///         "IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII",
    ///     )?,
    /// );
    ///
    /// let mut assembler = Assembler::default();
    /// let merged = assembler
    ///     .process_pair(&pair)?
    ///     .expect("this fixture has an acceptable overlap");
    ///
    /// assert_eq!(merged.id(), "read-1");
    /// assert_eq!(merged.sequence_bytes().len(), merged.quality_bytes().len());
    /// # Ok(())
    /// # }
    /// ```
    ///
    /// A pair returns `Ok(None)` when overlap search finds no acceptable candidate or overlap
    /// validation rejects the candidate.
    ///
    /// # Errors
    ///
    /// Returns an error if pairing, overlap discovery, merging, correction, or record construction
    /// cannot complete. Expected overlap-search and validation rejections return `Ok(None)`.
    pub fn process_pair<R>(&mut self, pair: &PairInput<R>) -> Result<Option<OwnedSequenceRead>>
    where
        R: SeqRecordView,
    {
        let Some(overlap) = self.on_pair(pair)?.find_overlap()?.found() else {
            return Ok(None);
        };
        let validated = match overlap.validate() {
            Ok(validated) => validated,
            Err(Error::Validation(
                ValidationError::InsufficientOverlapLength { .. }
                | ValidationError::ExcessiveObservedMismatchRate { .. },
            )) => return Ok(None),
            Err(error) => return Err(error),
        };
        let read = validated.merge()?.correct()?.into_owned_read()?;
        Ok(Some(read))
    }

    /// Process an iterator of paired records with this assembler configuration.
    ///
    /// Each output item corresponds to one input pair and is returned as a
    /// `Result` so callers can decide whether to fail-fast or handle per-pair
    /// errors inline.
    pub fn process_iter<'asm, I, R>(&'asm mut self, pairs: I) -> ProcessIter<'asm, I::IntoIter>
    where
        I: IntoIterator<Item = PairInput<R>> + 'asm,
        R: SeqRecordView + 'asm,
    {
        ProcessIter {
            assembler: self,
            iter: pairs.into_iter(),
        }
    }

    /// Process an iterator of paired records with a custom per-pair pipeline closure.
    ///
    /// This advanced entrypoint enables callers to choose explicit branch ordering
    /// for each pair while preserving the same per-item `Result` behavior as
    /// [`Assembler::process_iter`]. Use this when you intentionally need a non-default
    /// operation order, unvalidated intermediate slices, or mixed terminal output types.
    pub fn process_iter_with<'asm, I, R, O, F>(
        &'asm mut self,
        pairs: I,
        mut f: F,
    ) -> impl Iterator<Item = Result<O>> + 'asm
    where
        I: IntoIterator<Item = PairInput<R>> + 'asm,
        R: SeqRecordView + 'asm,
        F: for<'scratch, 'pair> FnMut(PairReady<'scratch, 'pair, R>) -> Result<O> + 'asm,
    {
        pairs.into_iter().map(move |pair| {
            let ready = self.on_pair(&pair)?;
            f(ready)
        })
    }

    /// Begin explicit per-pair processing flow.
    ///
    /// This entrypoint exists to preserve fluent per-pair APIs while collection
    /// APIs are layered on top.
    ///
    /// ```rust
    /// use libpairassembly::prelude::*;
    ///
    /// # fn main() -> libpairassembly::Result<()> {
    /// let pair = PairInput::new(
    ///     SequenceRead::try_new(
    ///         "read-1",
    ///         "ACGTTGCAGTACGATCGTACGGAATTCGCCGATGACTGACCTAGGTCAGTACGATC",
    ///         "IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII",
    ///     )?,
    ///     SequenceRead::try_new(
    ///         "read-1",
    ///         "GATCGTACTGACCTAGGTCAGTCATCGGCGAATTCCGTACGATCGTACTGCAACGT",
    ///         "IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII",
    ///     )?,
    /// );
    /// let mut assembler = Assembler::default();
    ///
    /// let merged = assembler
    ///     .on_pair(&pair)?
    ///     .find_overlap()?
    ///     .and_then_found(|overlap| overlap.validate()?.merge()?.correct()?.into_owned_read())?;
    ///
    /// assert!(merged.is_some());
    /// # Ok(())
    /// # }
    /// ```
    ///
    /// # Errors
    ///
    /// Returns an error only if pair initialization fails.
    pub fn on_pair<'scratch, 'pair, R>(
        &'scratch mut self,
        pair: &'pair PairInput<R>,
    ) -> Result<PairReady<'scratch, 'pair, R>>
    where
        R: SeqRecordView,
    {
        let read_pair = pair.try_into_read_pair()?;
        let Self { config, scratch } = self;
        let oriented = scratch.orient(read_pair);
        Ok(PairContext {
            config,
            input: pair,
            read_pair,
            overlap: oriented,
            validation_metrics: None,
            _marker: PhantomData,
        })
    }
}

impl Default for Assembler {
    fn default() -> Self {
        Self::from_config(AssemblerConfig::default())
    }
}

/// Builder for [`Assembler`].
#[derive(Debug, Clone, Default)]
pub struct AssemblerBuilder {
    config: AssemblerConfig,
}

impl AssemblerBuilder {
    /// Set overlap detection parameters.
    #[must_use]
    pub fn with_overlap_params(mut self, overlap: OverlapParams) -> Self {
        self.config.overlap = overlap;
        self
    }

    /// Set overlap validation parameters.
    #[must_use]
    pub fn with_validator(mut self, validator: OverlapValidator) -> Self {
        self.config.validator = validator;
        self
    }

    /// Set merge-stage parameters.
    #[must_use]
    pub fn with_merge_params(mut self, merge: MergeParams) -> Self {
        self.config.merge = merge;
        self
    }

    /// Set quality-correction parameters.
    #[must_use]
    pub fn with_correction_params(mut self, correction: CorrectionParams) -> Self {
        self.config.correction = correction;
        self
    }

    /// Finalize and return the configured assembler.
    ///
    /// # Errors
    ///
    /// This currently does not fail in practice, but returns `Result` to keep
    /// construction compatible with configuration validation during build.
    pub fn build(self) -> Result<Assembler> {
        Ok(Assembler::from_config(self.config))
    }
}
