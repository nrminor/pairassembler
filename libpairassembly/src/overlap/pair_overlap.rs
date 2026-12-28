use super::{HasOrientedPairSlices, OrientedPairSlices, OverlapBounds, OverlapSpan};
use crate::{Result, correct::CorrectedOrientedPair};

impl<'a> From<&'a CorrectedOrientedPair> for PairOverlap<'a, 'a> {
    fn from(pair: &'a CorrectedOrientedPair) -> Self {
        // Correction only overwrites bases and scores in fixed-length slices.
        // The original checked bounds still describe both corrected mates.
        Self {
            slices: OrientedPairSlices {
                id: pair.pair_id(),
                fwd_seq: pair.forward_sequence(),
                fwd_quality_score_bytes: pair.forward_quality_score_bytes(),
                rev_seq_rc: pair.reverse_sequence_rc(),
                rev_quality_score_bytes_rc: pair.reverse_quality_score_bytes_rc(),
            },
            bounds: pair.overlap_bounds(),
        }
    }
}

#[derive(Debug, Clone, Copy)]
pub struct PairOverlap<'pair, 'scratch> {
    slices: OrientedPairSlices<'pair, 'scratch>,
    bounds: OverlapBounds,
}

impl<'pair, 'scratch> PairOverlap<'pair, 'scratch> {
    #[must_use]
    pub fn len(&self) -> usize {
        self.bounds.overlap_len()
    }

    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    #[must_use]
    pub fn forward_start_offset(&self) -> usize {
        self.bounds.fwd_start_offset()
    }

    #[must_use]
    pub fn forward_end_offset(&self) -> usize {
        self.bounds.fwd_end_offset()
    }

    #[must_use]
    pub fn reverse_start_offset(&self) -> usize {
        self.bounds.rev_start_offset()
    }

    #[must_use]
    pub fn reverse_end_offset(&self) -> usize {
        self.bounds.rev_end_offset()
    }

    #[must_use]
    pub fn forward_sequence(&self) -> &[u8] {
        &self.slices.forward_sequence()[self.bounds.forward_range()]
    }

    #[must_use]
    pub fn forward_qualities(&self) -> &[u8] {
        &self.slices.forward_quality_score_bytes()[self.bounds.forward_range()]
    }

    #[must_use]
    pub fn reverse_sequence(&self) -> &[u8] {
        &self.slices.reverse_sequence_rc()[self.bounds.reverse_range()]
    }

    #[must_use]
    pub fn reverse_qualities(&self) -> &[u8] {
        &self.slices.reverse_quality_score_bytes_rc()[self.bounds.reverse_range()]
    }

    #[must_use]
    pub fn overlap_windows(&self) -> (&[u8], &[u8]) {
        (self.forward_sequence(), self.reverse_sequence())
    }

    #[must_use]
    pub fn overlap_quality_windows(&self) -> (&[u8], &[u8]) {
        (self.forward_qualities(), self.reverse_qualities())
    }

    #[inline]
    pub(crate) fn oriented_slices(&self) -> &OrientedPairSlices<'pair, 'scratch> {
        &self.slices
    }

    #[inline]
    pub(crate) fn bounds(&self) -> OverlapBounds {
        self.bounds
    }

    pub(crate) fn from_oriented_slices(
        slices: OrientedPairSlices<'pair, 'scratch>,
        bounds: OverlapBounds,
    ) -> Result<Self> {
        slices.validate_overlap_bounds(bounds)?;
        Ok(Self { slices, bounds })
    }

    pub(super) fn from_span(
        slices: OrientedPairSlices<'pair, 'scratch>,
        span: OverlapSpan,
    ) -> Result<Self> {
        Self::from_oriented_slices(slices, span.bounds())
    }
}

#[cfg(test)]
mod tests {
    use super::{OrientedPairSlices, OverlapBounds, PairOverlap};
    use crate::{Error, errors::OverlapError};

    #[test]
    fn test_pair_overlap_rejects_forward_out_of_bounds() {
        let result = PairOverlap::from_oriented_slices(
            OrientedPairSlices {
                id: "read",
                fwd_seq: b"ACGTACGT",
                fwd_quality_score_bytes: &[40; 8],
                rev_seq_rc: b"ACGTACGT",
                rev_quality_score_bytes_rc: &[40; 8],
            },
            OverlapBounds::new(4, 5, 0),
        );
        assert!(matches!(
            result,
            Err(Error::Overlap(OverlapError::IndexOutOfBounds {
                read: "fwd_mate",
                index: 8,
                length: 8,
            }))
        ));
    }

    #[test]
    fn test_pair_overlap_rejects_wrapping_end_offsets() {
        let slices = OrientedPairSlices {
            id: "read",
            fwd_seq: b"AC",
            fwd_quality_score_bytes: &[40; 2],
            rev_seq_rc: b"AC",
            rev_quality_score_bytes_rc: &[40; 2],
        };
        for (bounds, mate) in [
            (OverlapBounds::new(2, usize::MAX, 0), "fwd_mate"),
            (OverlapBounds::new(2, 0, usize::MAX), "rev_mate"),
        ] {
            assert!(matches!(
                PairOverlap::from_oriented_slices(slices, bounds),
                Err(Error::Overlap(OverlapError::IndexOutOfBounds {
                    read,
                    index: usize::MAX,
                    length: 2,
                })) if read == mate
            ));
        }
    }

    #[test]
    fn test_pair_overlap_rejects_reverse_out_of_bounds() {
        let result = PairOverlap::from_oriented_slices(
            OrientedPairSlices {
                id: "read",
                fwd_seq: b"ACGTACGT",
                fwd_quality_score_bytes: &[40; 8],
                rev_seq_rc: b"ACG",
                rev_quality_score_bytes_rc: &[40; 3],
            },
            OverlapBounds::new(4, 2, 0),
        );
        assert!(matches!(
            result,
            Err(Error::Overlap(OverlapError::IndexOutOfBounds {
                read: "rev_mate",
                index: 3,
                length: 3,
            }))
        ));
    }
}
