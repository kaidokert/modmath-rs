//! [`ModExp`] from `krabi-crypto-hal`, computed by this crate.

use crate::field::{Field, MontStorage};
use crate::montgomery::{CiosMontMul, CiosMontMulCt};
use crate::{NonCt, Parity, WideMul};
use const_num_traits::{
    ByteSliceErrorKind, Ct, CtIsZero, CtParity, FromByteSlice, HasPersonality, Nct, One,
    Personality, ToBytes, WithPrecision, WrappingAdd, WrappingMul, WrappingSub, Zero,
    ops::overflowing::OverflowingAdd,
};
use core::fmt;
use core::marker::PhantomData;
use core::ops::{BitAnd, ShrAssign};
use krabi_crypto_hal::alg::PublicExp;
use krabi_crypto_hal::{ErrorKind, ErrorType, ModExp};
use modmath_cios::CiosRowOps;
use subtle::{ConditionallySelectable, ConstantTimeLess};
use zeroize::{Zeroize, Zeroizing};

/// Modular exponentiation over carrier `T`, as a machine.
///
/// The widest modulus is whatever `T` holds; a wider one is
/// [`ErrorKind::Length`]. [`ModExp<PublicExp>`] is implemented for every
/// carrier, and [`exp_secret`](Self::exp_secret) only for one whose
/// personality is [`Ct`].
///
/// On a [`Ct`] carrier the base and the result are treated as secret by
/// both, and wiped.
///
/// ```compile_fail,E0599
/// use const_num_traits::Nct;
/// use fixed_bigint::HeaplessBigInt;
/// use modmath::SoftModExp;
///
/// let mut machine = SoftModExp::<HeaplessBigInt<u32, 8, Nct>>::new();
/// let mut out = [0u8; 1];
/// machine.exp_secret(&[2], &[3], &[7], &mut out);
/// ```
pub struct SoftModExp<T>(PhantomData<fn() -> T>);

impl<T> SoftModExp<T> {
    pub const fn new() -> Self {
        Self(PhantomData)
    }
}

// Written out so that none of them asks anything of `T`.
impl<T> Default for SoftModExp<T> {
    fn default() -> Self {
        Self::new()
    }
}

impl<T> Clone for SoftModExp<T> {
    fn clone(&self) -> Self {
        *self
    }
}

impl<T> Copy for SoftModExp<T> {}

impl<T> fmt::Debug for SoftModExp<T> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str("SoftModExp")
    }
}

/// Exponentiation by a public exponent on a carrier of personality `P`, once
/// the operand lengths have been checked against each other.
///
/// Keyed by `P` so the variable-time and constant-time carriers can each have
/// a blanket implementation. The module is private, so no other crate can
/// name this trait to implement it.
pub trait PublicPow<P: Personality>: Sized {
    fn public_pow(
        base: &[u8],
        exponent: &[u8],
        modulus: &[u8],
        out: &mut [u8],
    ) -> Result<(), ErrorKind>;
}

/// What the constant-time paths ask of a carrier, apart from its personality.
pub trait CtCarrier:
    Copy
    + PartialEq
    + Zero
    + One
    + WrappingMul<Output = Self>
    + WrappingAdd<Output = Self>
    + WrappingSub<Output = Self>
    + MontStorage
    + WithPrecision
    + WideMul
    + CiosMontMulCt
    + CiosRowOps<Word: ToBytes>
    + CtIsZero
    + CtParity
    + ConditionallySelectable
    + ConstantTimeLess
    + BitAnd<Output = Self>
    + FromByteSlice
    + Zeroize
{
}

impl<T> CtCarrier for T where
    T: Copy
        + PartialEq
        + Zero
        + One
        + WrappingMul<Output = T>
        + WrappingAdd<Output = T>
        + WrappingSub<Output = T>
        + MontStorage
        + WithPrecision
        + WideMul
        + CiosMontMulCt
        + CiosRowOps<Word: ToBytes>
        + CtIsZero
        + CtParity
        + ConditionallySelectable
        + ConstantTimeLess
        + BitAnd<Output = T>
        + FromByteSlice
        + Zeroize
{
}

impl<T> PublicPow<Nct> for T
where
    T: Copy
        + PartialEq
        + PartialOrd
        + Zero
        + One
        + WrappingMul<Output = T>
        + WrappingAdd<Output = T>
        + WrappingSub<Output = T>
        + OverflowingAdd<Output = T>
        + Parity
        + NonCt
        + MontStorage
        + WithPrecision
        + WideMul
        + CiosMontMul
        + CiosRowOps<Word: ToBytes>
        + FromByteSlice
        + ShrAssign<usize>,
{
    fn public_pow(
        base: &[u8],
        exponent: &[u8],
        modulus: &[u8],
        out: &mut [u8],
    ) -> Result<(), ErrorKind> {
        let n: T = parse(modulus)?;
        check_modulus(modulus)?;
        let precision = n.bits_precision();
        let base = parse::<T>(base)?.widen_to_precision(precision);
        let exponent = parse::<T>(exponent)?.widen_to_precision(precision);
        if base >= n {
            return Err(ErrorKind::InvalidInput);
        }
        let field = Field::<T, Nct>::new(n).ok_or(ErrorKind::InvalidInput)?;
        write_be(
            &field.into_raw(&field.exp(&field.reduce(&base), &exponent)),
            out,
        );
        Ok(())
    }
}

// Without the personality bound a variable-time carrier that happens to
// implement the `subtle` traits would match both implementations.
impl<T: HasPersonality<P = Ct> + CtCarrier> PublicPow<Ct> for T {
    fn public_pow(
        base: &[u8],
        exponent: &[u8],
        modulus: &[u8],
        out: &mut [u8],
    ) -> Result<(), ErrorKind> {
        let n: T = parse(modulus)?;
        check_modulus(modulus)?;
        let base = parse_secret(base, &n)?;
        let exponent = parse::<T>(exponent)?.widen_to_precision(n.bits_precision());
        check_base(&*base, &n)?;
        let field = ct_field(n)?;
        let power =
            Zeroizing::new(field.into_raw(&field.exp_public_exp(&field.reduce(&base), &exponent)));
        write_be(&*power, out);
        Ok(())
    }
}

/// Reached only for an out-of-range base, so the branch says nothing about a
/// valid call's operands.
fn check_base<T: ConstantTimeLess>(base: &T, modulus: &T) -> Result<(), ErrorKind> {
    if bool::from(base.ct_lt(modulus)) {
        Ok(())
    } else {
        Err(ErrorKind::InvalidInput)
    }
}

/// The masked constructor, so neither kind needs a variable-time comparison
/// from the carrier.
fn ct_field<T: CtCarrier>(modulus: T) -> Result<Zeroizing<Field<T, Ct>>, ErrorKind> {
    Option::<Field<T, Ct>>::from(Field::try_new_odd_ct(modulus))
        .map(Zeroizing::new)
        .ok_or(ErrorKind::InvalidInput)
}

fn check_lengths(
    base: &[u8],
    exponent: &[u8],
    modulus: &[u8],
    out: &[u8],
) -> Result<(), ErrorKind> {
    let width = modulus.len();
    let fits = |operand: &[u8]| !operand.is_empty() && operand.len() <= width;
    if width == 0 || out.len() != width || !fits(base) || !fits(exponent) {
        return Err(ErrorKind::Length);
    }
    Ok(())
}

/// Branches on octets of a modulus that may be secret, but only an invalid
/// modulus takes them: a valid one is odd with a non-zero first octet.
fn check_modulus(modulus: &[u8]) -> Result<(), ErrorKind> {
    let low = modulus[modulus.len() - 1];
    if modulus[0] == 0 || low & 1 == 0 || modulus == [1] {
        return Err(ErrorKind::InvalidInput);
    }
    Ok(())
}

fn parse<T: FromByteSlice>(octets: &[u8]) -> Result<T, ErrorKind> {
    T::from_be_slice(octets).map_err(|error| match error.kind {
        ByteSliceErrorKind::Overflow | ByteSliceErrorKind::Empty => ErrorKind::Length,
    })
}

/// A secret value operand at the modulus's width: a runtime-width carrier
/// parses a short slice narrow, and width-sensitive field code needs ring
/// width. The narrow value is wiped as well as the widened one.
fn parse_secret<T: CtCarrier>(octets: &[u8], modulus: &T) -> Result<Zeroizing<T>, ErrorKind> {
    let narrow = Zeroizing::new(parse::<T>(octets)?);
    Ok(Zeroizing::new(
        (*narrow).widen_to_precision(modulus.bits_precision()),
    ))
}

/// Writes through the carrier's words: its byte-array conversion is not
/// available in every configuration of every carrier.
fn write_be<T>(value: &T, out: &mut [u8])
where
    T: CiosRowOps<Word: ToBytes>,
{
    let word_size = core::mem::size_of::<T::Word>();
    for (index, chunk) in out.rchunks_mut(word_size).enumerate() {
        if index < value.word_count() {
            let word = value.word(index).to_le_bytes();
            for (octet, &low_first) in chunk.iter_mut().rev().zip(word.as_ref()) {
                *octet = low_first;
            }
        } else {
            chunk.fill(0);
        }
    }
}

impl<T> ErrorType for SoftModExp<T> {
    type Error = ErrorKind;
}

impl<T> ModExp<PublicExp> for SoftModExp<T>
where
    T: HasPersonality + PublicPow<T::P>,
{
    fn exp(
        &mut self,
        base: &[u8],
        exponent: &[u8],
        modulus: &[u8],
        out: &mut [u8],
    ) -> Result<(), ErrorKind> {
        check_lengths(base, exponent, modulus, out)?;
        T::public_pow(base, exponent, modulus, out)
    }
}

impl<T> SoftModExp<T>
where
    T: HasPersonality<P = Ct> + CtCarrier,
{
    /// Modular exponentiation whose running time does not depend on the
    /// exponent, the base or the result: a raw RSA private operation. It
    /// is not blinded. Operands follow [`ModExp`]'s rules, except that a
    /// base at or above the modulus is reduced rather than rejected:
    /// rejecting it would answer whether a chosen base is below a secret
    /// modulus, such as an RSA-CRT prime.
    ///
    /// The operands, the field and the result are wiped. Temporaries
    /// inside the exponentiation itself are not.
    pub fn exp_secret(
        &mut self,
        base: &[u8],
        exponent: &[u8],
        modulus: &[u8],
        out: &mut [u8],
    ) -> Result<(), ErrorKind> {
        check_lengths(base, exponent, modulus, out)?;
        let n = Zeroizing::new(parse::<T>(modulus)?);
        check_modulus(modulus)?;
        let base = parse_secret(base, &*n)?;
        let exponent = parse_secret(exponent, &*n)?;
        // No range check: Montgomery conversion reduces any base below R,
        // and no wider base gets past the length check.
        let field = ct_field(*n)?;
        let power = Zeroizing::new(field.into_raw(&field.exp(&field.reduce(&base), &exponent)));
        write_be(&*power, out);
        Ok(())
    }
}
