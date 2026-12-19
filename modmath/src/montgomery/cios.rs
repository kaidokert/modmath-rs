//! CIOS (Coarsely Integrated Operand Scanning) Montgomery multiplication.
//!
//! Interleaves multiplication and reduction in a single pass, using
//! 2N²+N limb multiplies instead of 3N² for separate wide-mul + REDC.
//!
//! The algorithm is generic over [`CiosRowOps`] (in the leaf
//! `modmath-cios` crate), which exposes infallible limb access and the
//! two CIOS row kernels. modmath never touches raw limb arrays.

use const_num_traits::BorrowingSub;
use const_num_traits::ops::ct::CtIsZero;
use const_num_traits::ops::overflowing::OverflowingAdd;
use const_num_traits::{One, WrappingMul, Zero};
use modmath_cios::CiosRowOps;
use subtle::Choice;

/// CIOS Montgomery multiplication — variable-time: `a * b * R⁻¹ mod modulus`.
///
/// Both `a` and `b` must be in Montgomery form and in `[0, modulus)`.
/// `n_prime_0` is the lowest word of `−N⁻¹ mod R`.
///
/// The algorithm fuses multiplication and REDC into a single double-loop,
/// saving ~25 % of limb multiplies compared to separate wide-mul + REDC.
///
/// Final reduction is a predicted branch. Timing leaks operand magnitude.
/// Use [`cios_montgomery_mul_ct`] in CT-sensitive paths (private-key
/// operations, secret scalar multiplication). For verify / public-key
/// paths the branched version is significantly faster — see `wide_redc`
/// docs for the cost breakdown.
pub fn cios_montgomery_mul<T>(a: &T, b: &T, modulus: &T, n_prime_0: T::Word) -> T
where
    T: CiosRowOps + PartialOrd + BorrowingSub<Output = T> + Copy,
    T::Word: const_num_traits::Zero
        + const_num_traits::One
        + const_num_traits::WrappingMul<Output = T::Word>
        + const_num_traits::ops::overflowing::OverflowingAdd<Output = T::Word>
        + core::ops::Add<Output = T::Word>,
{
    debug_assert!(a < modulus, "CIOS input a must be in [0, modulus)");
    debug_assert!(b < modulus, "CIOS input b must be in [0, modulus)");

    let n = modulus.word_count();
    let zero = <T::Word as Zero>::zero();
    let one = <T::Word as One>::one();
    let mut acc = modulus.cios_accumulator();
    let mut acc_hi = zero;
    let mut acc_hi2 = zero;

    for i in 0..n {
        let ai = a.word(i);

        // Phase 1: acc += a[i] * b
        let carry = T::mul_acc_row(ai, b, &mut acc, zero);
        let (sum, overflow) = acc_hi.overflowing_add(carry);
        acc_hi = sum;
        if overflow {
            acc_hi2 = acc_hi2 + one;
        }

        // Compute reduction factor: m = acc[0] * n_prime_0 (mod word)
        let m = acc.word(0).wrapping_mul(n_prime_0);

        // Phase 2: [acc, acc_hi] = ([acc, acc_hi] + m * modulus) >> word_bits
        let new_overflow = T::mul_acc_shift_row(m, modulus, &mut acc, acc_hi);
        debug_assert!(
            new_overflow == zero || new_overflow == one,
            "mul_acc_shift_row must return 0 or 1"
        );
        acc_hi = acc_hi2 + new_overflow;
        acc_hi2 = zero;
    }

    // Final conditional subtraction
    if acc_hi > zero || acc >= *modulus {
        let (result, _) = <T as BorrowingSub>::borrowing_sub(acc, *modulus, false);
        acc = result;
    }
    acc
}

/// CIOS Montgomery multiplication — constant-time finalize.
///
/// Same algorithm as [`cios_montgomery_mul`] but performs the final
/// conditional subtraction branchlessly via `subtle::ConditionallySelectable`,
/// removing the operand-magnitude side-channel.
///
/// `acc_hi` is a `T::Word`; its `CtIsZero` provides the "high half
/// nonzero" test. The "low half ≥ modulus" test is free — the borrow
/// flag from `borrowing_sub` already encodes `acc < modulus`.
pub fn cios_montgomery_mul_ct<T>(a: &T, b: &T, modulus: &T, n_prime_0: T::Word) -> T
where
    T: CiosRowOps + BorrowingSub<Output = T> + subtle::ConditionallySelectable + Copy,
    T::Word: const_num_traits::Zero
        + const_num_traits::One
        + const_num_traits::WrappingMul<Output = T::Word>
        + const_num_traits::CtIsZero
        + const_num_traits::ops::overflowing::OverflowingAdd<Output = T::Word>
        + core::ops::Add<Output = T::Word>
        + From<bool>,
{
    let n = modulus.word_count();
    let zero = <T::Word as Zero>::zero();
    let one = <T::Word as One>::one();
    let mut acc = modulus.cios_accumulator();
    let mut acc_hi = zero;
    let mut acc_hi2 = zero;

    for i in 0..n {
        let ai = a.word(i);

        let carry = T::mul_acc_row(ai, b, &mut acc, zero);
        let (sum, overflow) = acc_hi.overflowing_add(carry);
        acc_hi = sum;
        // A carry flag widened to a word is data, not control flow, so it
        // needs no `Choice`; each `Choice` built from a `u8` costs a
        // `black_box` barrier.
        acc_hi2 = acc_hi2 + T::Word::from(overflow);

        let m = acc.word(0).wrapping_mul(n_prime_0);

        let new_overflow = T::mul_acc_shift_row(m, modulus, &mut acc, acc_hi);
        debug_assert!(
            new_overflow == zero || new_overflow == one,
            "mul_acc_shift_row must return 0 or 1"
        );
        acc_hi = acc_hi2 + new_overflow;
        acc_hi2 = zero;
    }

    // Final reduction: the borrow flag from BorrowingSub already
    // encodes `acc < modulus` — no separate compare needed.
    let (sub_result, borrow) = <T as BorrowingSub>::borrowing_sub(acc, *modulus, false);
    // Combine the two conditions as bits and build one `Choice`: every
    // `Choice` operator re-enters `black_box`.
    let acc_hi_nonzero = 1 ^ acc_hi.ct_is_zero().unwrap_u8();
    let needs_sub = Choice::from(acc_hi_nonzero | (!borrow) as u8);
    T::conditional_select(&acc, &sub_result, needs_sub)
}

/// Convenience trait: types that support variable-time CIOS Montgomery multiplication.
///
/// Implemented automatically for any `T: MulAccOps + PartialOrd + BorrowingSub`
/// with the required `Word` bounds. Higher-level code (e.g. `MontgomeryCtx`)
/// can bound on this trait instead of requiring knowledge of `MulAccOps::Word`
/// or the CIOS call signature. For CT-sensitive paths, see [`CiosMontMulCt`].
pub trait CiosMontMul: CiosRowOps + PartialOrd + BorrowingSub<Output = Self> + Copy {
    fn cios_mont_mul(a: &Self, b: &Self, modulus: &Self, n_prime: &Self) -> Self;
}

impl<T> CiosMontMul for T
where
    T: CiosRowOps + PartialOrd + BorrowingSub<Output = T> + Copy,
    T::Word: const_num_traits::Zero
        + const_num_traits::One
        + const_num_traits::WrappingMul<Output = T::Word>
        + const_num_traits::ops::overflowing::OverflowingAdd<Output = T::Word>
        + core::ops::Add<Output = T::Word>,
{
    #[inline]
    fn cios_mont_mul(a: &Self, b: &Self, modulus: &Self, n_prime: &Self) -> Self {
        cios_montgomery_mul(a, b, modulus, n_prime.word(0))
    }
}

/// Constant-time analog of [`CiosMontMul`].
///
/// Implemented automatically for any
/// `T: MulAccOps + BorrowingSub + ConditionallySelectable` with the
/// required `Word` bounds (including `ConstantTimeEq`). Calls
/// [`cios_montgomery_mul_ct`] under the hood.
pub trait CiosMontMulCt:
    CiosRowOps + BorrowingSub<Output = Self> + subtle::ConditionallySelectable + Copy
{
    fn cios_mont_mul_ct(a: &Self, b: &Self, modulus: &Self, n_prime: &Self) -> Self;
}

impl<T> CiosMontMulCt for T
where
    T: CiosRowOps + BorrowingSub<Output = T> + subtle::ConditionallySelectable + Copy,
    T::Word: const_num_traits::Zero
        + const_num_traits::One
        + const_num_traits::WrappingMul<Output = T::Word>
        + const_num_traits::CtIsZero
        + const_num_traits::ops::overflowing::OverflowingAdd<Output = T::Word>
        + core::ops::Add<Output = T::Word>
        + From<bool>,
{
    #[inline]
    fn cios_mont_mul_ct(a: &Self, b: &Self, modulus: &Self, n_prime: &Self) -> Self {
        cios_montgomery_mul_ct(a, b, modulus, n_prime.word(0))
    }
}

#[cfg(test)]
mod smoke_tests {
    use super::*;
    use crate::montgomery::compute_n_prime_newton;
    use const_num_traits::BitsPrecision;

    /// New CIOS via `CiosRowOps` must match the existing wide-REDC
    /// `wide_montgomery_mul` reference for every `(a, b)` modulo a small
    /// prime. Generated per primitive — validates the trait surface
    /// end-to-end on the built-in single-word impls alone.
    macro_rules! cios_smoke_test {
        ($name:ident, $t:ty) => {
            #[test]
            fn $name() {
                let modulus: $t = 13;
                let n_prime = compute_n_prime_newton(modulus, modulus.bits_precision() as usize);
                for a in 0..modulus {
                    for b in 0..modulus {
                        let direct = crate::montgomery::basic_mont::wide_montgomery_mul(
                            a, b, modulus, n_prime,
                        );
                        let via_cios = cios_montgomery_mul(&a, &b, &modulus, n_prime);
                        assert_eq!(direct, via_cios, "CIOS mismatch at a={a}, b={b}");
                    }
                }
            }
        };
    }

    cios_smoke_test!(cios_u8_matches_wide_montgomery_mul_small, u8);
    cios_smoke_test!(cios_u16_matches_wide_montgomery_mul_small, u16);
    cios_smoke_test!(cios_u32_matches_wide_montgomery_mul_small, u32);
    cios_smoke_test!(cios_u64_matches_wide_montgomery_mul_small, u64);
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::montgomery::basic_mont::{
        compute_n_prime_newton, compute_r_mod_n, compute_r2_mod_n, wide_montgomery_mul, wide_redc,
    };
    use const_num_traits::BitsPrecision;
    use const_num_traits::Ct;
    use fixed_bigint::FixedUInt;

    /// Compile-time check: CiosMontMul must be usable as a generic bound
    /// without requiring the consumer to constrain `T::Word`.
    fn _assert_generic_bound<T: CiosMontMul>() {}

    /// Verify CIOS matches wide_montgomery_mul for u8 FixedUInt.
    #[test]
    fn test_cios_vs_wide_redc_u8() {
        type U16 = FixedUInt<u8, 2>;

        let modulus = U16::from(13u16);
        let w = modulus.bits_precision() as usize;
        let n_prime = compute_n_prime_newton(modulus, w);
        let r_mod_n = compute_r_mod_n(modulus, w);
        let r2_mod_n = compute_r2_mod_n(r_mod_n, modulus, w);

        // Test all pairs in [0, 13)
        for a_val in 0u16..13 {
            for b_val in 0u16..13 {
                let a = U16::from(a_val);
                let b = U16::from(b_val);

                // Convert to Montgomery form
                let (lo, hi) = crate::WideMul::wide_mul(&a, &r2_mod_n);
                let a_m = wide_redc(lo, hi, modulus, n_prime);
                let (lo, hi) = crate::WideMul::wide_mul(&b, &r2_mod_n);
                let b_m = wide_redc(lo, hi, modulus, n_prime);

                // Multiply via wide-REDC (reference)
                let expected = wide_montgomery_mul(a_m, b_m, modulus, n_prime);

                // Multiply via CIOS
                let got = cios_montgomery_mul(&a_m, &b_m, &modulus, n_prime.word(0));

                assert_eq!(
                    got, expected,
                    "CIOS mismatch for {a_val}*{b_val} mod 13: got {got:?}, expected {expected:?}"
                );
            }
        }
    }

    /// Verify CIOS with a larger type (u32 words, 4 limbs = 128-bit).
    #[test]
    fn test_cios_u32x4() {
        type U128 = FixedUInt<u32, 4>;

        let modulus = !U128::from(0u64) - U128::from(58u64); // 2^128 - 59 (odd)
        let w = modulus.bits_precision() as usize;
        let n_prime = compute_n_prime_newton(modulus, w);
        let r_mod_n = compute_r_mod_n(modulus, w);
        let r2_mod_n = compute_r2_mod_n(r_mod_n, modulus, w);

        let test_vals = [0u64, 1, 2, 42, 0xDEAD_BEEF, 0xCAFE_BABE];
        for &a_val in &test_vals {
            for &b_val in &test_vals {
                let a = U128::from(a_val);
                let b = U128::from(b_val);

                let (lo, hi) = crate::WideMul::wide_mul(&a, &r2_mod_n);
                let a_m = wide_redc(lo, hi, modulus, n_prime);
                let (lo, hi) = crate::WideMul::wide_mul(&b, &r2_mod_n);
                let b_m = wide_redc(lo, hi, modulus, n_prime);

                let expected = wide_montgomery_mul(a_m, b_m, modulus, n_prime);
                let got = cios_montgomery_mul(&a_m, &b_m, &modulus, n_prime.word(0));

                assert_eq!(got, expected, "CIOS mismatch for {a_val:#x}*{b_val:#x}");
            }
        }
    }

    /// Verify CIOS round-trip: to_mont → CIOS multiply → from_mont = (a*b) mod N.
    #[test]
    fn test_cios_roundtrip() {
        type U128 = FixedUInt<u32, 4>;

        let modulus = !U128::from(0u64) - U128::from(58u64);
        let w = modulus.bits_precision() as usize;
        let n_prime = compute_n_prime_newton(modulus, w);
        let r_mod_n = compute_r_mod_n(modulus, w);
        let r2_mod_n = compute_r2_mod_n(r_mod_n, modulus, w);

        let a = U128::from(0xDEAD_BEEF_u64);
        let b = U128::from(0xCAFE_BABE_u64);

        // Convert to Montgomery form
        let (lo, hi) = crate::WideMul::wide_mul(&a, &r2_mod_n);
        let a_m = wide_redc(lo, hi, modulus, n_prime);
        let (lo, hi) = crate::WideMul::wide_mul(&b, &r2_mod_n);
        let b_m = wide_redc(lo, hi, modulus, n_prime);

        // CIOS multiply in Montgomery domain
        let result_m = cios_montgomery_mul(&a_m, &b_m, &modulus, n_prime.word(0));

        // Convert back
        let result = wide_redc(result_m, U128::from(0u64), modulus, n_prime);

        // Compare with basic_mod_mul_pr (inputs are tiny vs modulus, so naturally pre-reduced).
        let expected = crate::mul::basic_mod_mul_pr(a, b, modulus);
        assert_eq!(result, expected);
    }

    /// Test CiosMontMul convenience trait.
    #[test]
    fn test_cios_mont_mul_trait() {
        type U128 = FixedUInt<u32, 4>;

        let modulus = !U128::from(0u64) - U128::from(58u64);
        let w = modulus.bits_precision() as usize;
        let n_prime = compute_n_prime_newton(modulus, w);
        let r_mod_n = compute_r_mod_n(modulus, w);
        let r2_mod_n = compute_r2_mod_n(r_mod_n, modulus, w);

        let a = U128::from(42u64);
        let b = U128::from(69u64);
        let (lo, hi) = crate::WideMul::wide_mul(&a, &r2_mod_n);
        let a_m = wide_redc(lo, hi, modulus, n_prime);
        let (lo, hi) = crate::WideMul::wide_mul(&b, &r2_mod_n);
        let b_m = wide_redc(lo, hi, modulus, n_prime);

        // Use the trait method
        let result = CiosMontMul::cios_mont_mul(&a_m, &b_m, &modulus, &n_prime);
        let expected = wide_montgomery_mul(a_m, b_m, modulus, n_prime);
        assert_eq!(result, expected);
    }

    /// CT variant must produce the same output as the NCT path for all inputs.
    ///
    /// The precompute (Newton's iteration, r/r² mod N) runs on the Nct side
    /// for speed; the to-Montgomery REDC also runs in Nct. Only the CT CIOS
    /// call itself requires Ct-typed inputs (its `ConditionallySelectable`
    /// bound resolves only there). Convert via `.into()` for the CT call and
    /// `.forget_ct()` to bring the result back for equality.
    #[test]
    fn test_cios_ct_matches_nct_u8() {
        type U16 = FixedUInt<u8, 2>;
        type U16Ct = FixedUInt<u8, 2, Ct>;

        let modulus = U16::from(13u16);
        let w = modulus.bits_precision() as usize;
        let n_prime = compute_n_prime_newton(modulus, w);
        let r_mod_n = compute_r_mod_n(modulus, w);
        let r2_mod_n = compute_r2_mod_n(r_mod_n, modulus, w);
        let modulus_ct: U16Ct = modulus.into();

        for a_val in 0u16..13 {
            for b_val in 0u16..13 {
                let a = U16::from(a_val);
                let b = U16::from(b_val);
                let (lo, hi) = crate::WideMul::wide_mul(&a, &r2_mod_n);
                let a_m = wide_redc(lo, hi, modulus, n_prime);
                let (lo, hi) = crate::WideMul::wide_mul(&b, &r2_mod_n);
                let b_m = wide_redc(lo, hi, modulus, n_prime);

                let n_prime_0 = n_prime.word(0);
                let nct = cios_montgomery_mul(&a_m, &b_m, &modulus, n_prime_0);
                let a_m_ct: U16Ct = a_m.into();
                let b_m_ct: U16Ct = b_m.into();
                let ct = cios_montgomery_mul_ct(&a_m_ct, &b_m_ct, &modulus_ct, n_prime_0);
                assert_eq!(
                    nct,
                    ct.forget_ct(),
                    "CIOS CT mismatch for {a_val}*{b_val} mod 13"
                );
            }
        }
    }

    /// CT variant matches NCT at a larger type (128-bit modulus).
    #[test]
    fn test_cios_ct_matches_nct_u32x4() {
        type U128 = FixedUInt<u32, 4>;
        type U128Ct = FixedUInt<u32, 4, Ct>;

        let modulus = !U128::from(0u64) - U128::from(58u64);
        let w = modulus.bits_precision() as usize;
        let n_prime = compute_n_prime_newton(modulus, w);
        let r_mod_n = compute_r_mod_n(modulus, w);
        let r2_mod_n = compute_r2_mod_n(r_mod_n, modulus, w);
        let modulus_ct: U128Ct = modulus.into();

        let test_vals = [0u64, 1, 2, 42, 0xDEAD_BEEF, 0xCAFE_BABE];
        for &a_val in &test_vals {
            for &b_val in &test_vals {
                let a = U128::from(a_val);
                let b = U128::from(b_val);
                let (lo, hi) = crate::WideMul::wide_mul(&a, &r2_mod_n);
                let a_m = wide_redc(lo, hi, modulus, n_prime);
                let (lo, hi) = crate::WideMul::wide_mul(&b, &r2_mod_n);
                let b_m = wide_redc(lo, hi, modulus, n_prime);

                let n_prime_0 = n_prime.word(0);
                let nct = cios_montgomery_mul(&a_m, &b_m, &modulus, n_prime_0);
                let a_m_ct: U128Ct = a_m.into();
                let b_m_ct: U128Ct = b_m.into();
                let ct = cios_montgomery_mul_ct(&a_m_ct, &b_m_ct, &modulus_ct, n_prime_0);
                assert_eq!(
                    nct,
                    ct.forget_ct(),
                    "CIOS CT mismatch for {a_val:#x}*{b_val:#x}"
                );
            }
        }
    }

    /// Trait CiosMontMulCt is usable as a bound without constraining T::Word.
    fn _assert_ct_trait_bound<T: CiosMontMulCt>() {}

    /// `CiosRowOps` on fixed-bigint's `HeaplessBigInt` (fixed capacity,
    /// runtime length) — the runtime-width carrier the `cios_accumulator`
    /// override exists for. It cannot run the full CIOS driver here (no
    /// `BorrowingSub` yet, so the final conditional subtraction has no
    /// impl), so this exercises the trait surface directly: the
    /// accumulator is sized from the operand's runtime `len`, not a
    /// compile-time width, and the row kernel computes the right partial
    /// product.
    #[test]
    fn heapless_cios_row_ops() {
        use fixed_bigint::HeaplessBigInt;
        type H = HeaplessBigInt<u32, 4, const_num_traits::Nct>;

        // Two used limbs inside a capacity-4 carrier.
        let mult = H::from_limbs([7u32, 3, 0, 0], 2);

        // The accumulator sizes to the operand's runtime len (2), which
        // is the whole point of the `&self` accumulator override — a
        // no-arg `Default` would give word_count 0 and break the driver.
        let mut acc = <H as CiosRowOps>::cios_accumulator(&mult);
        assert_eq!(<H as CiosRowOps>::word_count(&acc), 2);

        // acc += 5 * [7, 3]  ->  [35, 15], no carry out.
        let carry = <H as CiosRowOps>::mul_acc_row(5, &mult, &mut acc, 0);
        assert_eq!(carry, 0);
        assert_eq!(<H as CiosRowOps>::word(&acc, 0), 35);
        assert_eq!(<H as CiosRowOps>::word(&acc, 1), 15);

        // Carry-out path: MAX * MAX = (2^32-1)^2 -> low word 1, high word
        // 2^32-2 carried out of the single limb.
        let one_limb = H::from_limbs([u32::MAX, 0, 0, 0], 1);
        let mut acc1 = <H as CiosRowOps>::cios_accumulator(&one_limb);
        let carry1 = <H as CiosRowOps>::mul_acc_row(u32::MAX, &one_limb, &mut acc1, 0);
        assert_eq!(<H as CiosRowOps>::word(&acc1, 0), 1);
        assert_eq!(carry1, u32::MAX - 1);
    }
}

// The CIOS driver's operating width is the modulus word count (public), not
// the multiplier's — so a HeaplessBigInt operand narrower than the modulus
// still reduces over the full modulus width. Guards the modulus-width (not
// operand-width) iteration count on runtime-len carriers (fixed carriers, where
// every operand is one width, can't expose the difference).
#[cfg(test)]
mod heapless_cios_montmul {
    use super::*;
    use crate::montgomery::{compute_n_prime_newton, compute_r_mod_n, compute_r2_mod_n};
    use fixed_bigint::HeaplessBigInt;

    type H = HeaplessBigInt<u32, 4, const_num_traits::Nct>;

    // Full a·b mod N via CIOS: reduce → mul → reduce back out of the domain.
    fn mont_mul(a: H, b: H, modulus: H) -> H {
        let w = modulus.word_count() * 32;
        let n_prime = compute_n_prime_newton(modulus, w);
        let r2 = compute_r2_mod_n(compute_r_mod_n(modulus, w), modulus, w);
        let np0 = n_prime.word(0);
        let a_m = cios_montgomery_mul(&a, &r2, &modulus, np0);
        let b_m = cios_montgomery_mul(&b, &r2, &modulus, np0);
        let p_m = cios_montgomery_mul(&a_m, &b_m, &modulus, np0);
        let one = H::from_limbs([1u32, 0, 0, 0], modulus.word_count() as u16);
        cios_montgomery_mul(&p_m, &one, &modulus, np0)
    }

    #[test]
    fn ct_variant_runs() {
        let m = H::from(13u8);
        let w = m.word_count() * 32;
        let n_prime = compute_n_prime_newton(m, w);
        let r2 = compute_r2_mod_n(compute_r_mod_n(m, w), m, w);
        let np0 = n_prime.word(0);
        // 7*R and 5*R in domain, CT multiply, CT back-convert.
        let a_m = cios_montgomery_mul_ct(&H::from(7u8), &r2, &m, np0);
        let b_m = cios_montgomery_mul_ct(&H::from(5u8), &r2, &m, np0);
        let p_m = cios_montgomery_mul_ct(&a_m, &b_m, &m, np0);
        let one = H::from(1u8);
        assert_eq!(cios_montgomery_mul_ct(&p_m, &one, &m, np0), H::from(9u8));
    }

    #[test]
    fn single_word_modulus() {
        let m = H::from(13u8);
        for (a, b, exp) in [(7u8, 5u8, 9u8), (12, 12, 1), (2, 11, 9), (0, 7, 0)] {
            assert_eq!(mont_mul(H::from(a), H::from(b), m), H::from(exp));
        }
    }

    #[test]
    fn multiword_modulus_narrow_operand() {
        // 2-word odd modulus 2^32 + 15; operands fit in one word (len 1 < 2).
        let m = H::from_limbs([15u32, 1, 0, 0], 2);
        // 70000 * 70000 = 4_900_000_000 ≡ 605_032_689 (mod 2^32 + 15).
        let want = H::from_limbs([605_032_689u32, 0, 0, 0], 1);
        let a = H::from_limbs([70000u32, 0, 0, 0], 1);
        assert_eq!(mont_mul(a, a, m), want);
    }
}
