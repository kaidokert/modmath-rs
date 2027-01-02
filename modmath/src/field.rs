//! `Field<T, P>` — Montgomery-form modular arithmetic context, parameterized
//! over the limb personality (`P: Personality`).
//!
//! This module owns the *generic* Montgomery surface (`mul`, `exp`, `add`,
//! `sub`, `reduce`, `into_raw`, `zero`, `one`); curve- or RSA-specific
//! specializations (`lazy_add`, Fermat `inv`, Solinas reduction, etc.) live
//! in consumer crates that wrap these types.
//!
//! ## Personality parameter
//!
//! `Field<T, P>` selects the *algorithm* at the modmath level (variable-
//! time CIOS with branching finalize vs. CT CIOS with conditional-select
//! finalize); the personality of `T` itself (e.g. `FixedUInt<W, N, Nct>`
//! vs `FixedUInt<W, N, Ct>`) selects the *limb-primitive* bodies. In
//! practice the two personalities co-vary at the construction site —
//! you build `Field<FixedUInt<W, N, Nct>, Nct>` for verify paths and
//! `Field<FixedUInt<W, N, Ct>, Ct>` for signing paths. Type aliases
//! [`FieldCt`] / [`FieldNct`] (and the matching [`ResidueCt`] /
//! [`ResidueNct`]) are the canonical per-personality spellings — they
//! read naturally at the call site and sidestep the type-inference
//! ambiguity that bare `Field::new(modulus)` hits when two `impl`
//! blocks (Nct/Ct) are both method-resolution candidates.
//!
//! Because the Nct and Ct algorithms have **different trait bounds on `T`**
//! (`T: CiosMontMul` for Nct vs `T: CiosMontMulCt + ConditionallySelectable`
//! for Ct), the per-personality method bodies live in separate `impl`
//! blocks rather than dispatching via `match P::TAG`. Only the bounds
//! shared by both algorithms (precompute, `new`, `zero`, `one`, the
//! residue brand) live in the common `impl<T, P: Personality>` block.
//!
//! ## Width under each personality (runtime-width carriers)
//!
//! The two finalize strategies treat operand *width* differently on a
//! runtime-width carrier (`HeaplessBigInt`), where stored length is a public
//! shape parameter rather than value-derived:
//!
//! - **Ct (conditional-select finalize):** `conditional_select(x, x − m, ge)`
//!   materializes both branches at the field width and selects between them, so
//!   the result is always carried at the modulus width — the finalize
//!   self-normalizes.
//! - **Nct (compare-branch finalize):** `if x ≥ m { x − m } else { x }` returns
//!   whichever branch at that branch's width; it does **not** widen a narrow
//!   input. Correctness therefore depends on operands already sitting at the
//!   modulus width, which the precompute/reduce path establishes via
//!   [`WithPrecision`](const_num_traits::WithPrecision) seeding (see
//!   `montgomery::basic_mont`). A residue entering narrower would fire its
//!   carry/borrow at the wrong bit — the width-seed hazard that seeding closes.
//!
//! ## Branding
//!
//! Each `Field<T, P>` instance is implicitly tagged by its borrow lifetime
//! `'f`, and the residues it produces carry that same brand plus the
//! personality parameter:
//!
//! ```ignore
//! let field = Field::new(modulus).unwrap();
//! let r: Residue<'_, U256, Nct> = field.reduce(&seven);
//! ```
//!
//! The borrow checker prevents a `Residue` from outliving its parent
//! `Field`, and the `P` parameter prevents an Nct residue from being fed
//! to a Ct method (and vice versa) at compile time. Covariance does not
//! prevent mixing residues from two `Field` instances built in the same
//! scope with the same `P` — a known limitation matched by ed25519's
//! `field.rs`. A generative brand
//! (`PhantomData<fn(&'f ()) -> &'f ()>` + closure) would close that gap
//! when a future consumer needs it.

use core::marker::PhantomData;

use const_num_traits::{Ct, Nct, Odd, Personality};

use crate::montgomery::basic_mont::{
    wide_montgomery_mul, wide_montgomery_mul_acc, wide_montgomery_mul_acc_ct,
    wide_montgomery_mul_ct, wide_redc, wide_redc_ct,
};
use crate::montgomery::{
    CiosMontMul, CiosMontMulCt, compute_n_prime_newton, compute_r_mod_n, compute_r2_mod_n,
};
use crate::parity::Parity;
use crate::wide_mul::WideMul;

/// Bound on the value stored in a [`Residue`]. With the `zeroize`
/// feature this requires `T: Zeroize`; otherwise it's vacuous.
#[cfg(feature = "zeroize")]
pub trait MontStorage: zeroize::Zeroize {}
#[cfg(feature = "zeroize")]
impl<T: zeroize::Zeroize> MontStorage for T {}

/// Bound on the value stored in a [`Residue`]. With the `zeroize`
/// feature this requires `T: Zeroize`; otherwise it's vacuous.
#[cfg(not(feature = "zeroize"))]
pub trait MontStorage {}
#[cfg(not(feature = "zeroize"))]
impl<T> MontStorage for T {}

// ---------------------------------------------------------------------------
// Field<T, P>
// ---------------------------------------------------------------------------

/// Montgomery context over modulus `T`, with algorithm choice driven by
/// the personality marker `P` (defaults to [`Nct`] = variable-time fast
/// path).
///
/// Use `Field<T, Nct>` for operations on **public** data only — signature
/// verification, RSA public-key encryption, anything whose inputs are not
/// secret. Use `Field<T, Ct>` (also reachable via the [`FieldCt`] type
/// alias) for secret-handling paths.
///
/// `Clone` is a trivial 4×`T` memcpy — it does NOT re-run the
/// `compute_r_mod_n` / `compute_r2_mod_n` precompute that `new()` does.
/// Callers building a `Field` once per key and then reusing it (e.g.
/// RSA-CRT) should clone the prebuilt instance rather than calling
/// `new()` again with the same modulus.
#[derive(Clone, Debug)]
pub struct Field<T, P: Personality = Nct> {
    modulus: T,
    n_prime: T,
    r_mod_n: T,
    r2_mod_n: T,
    _p: PhantomData<fn() -> P>,
}

/// Explicit only, with no `Drop`: a `Field` over a public modulus is commonly
/// a `const`, and a destructor would cost every such use a wipe and lose it
/// `'static` promotion. A caller whose modulus is secret (an RSA-CRT prime)
/// holds the field in `zeroize::Zeroizing`.
#[cfg(feature = "zeroize")]
impl<T: zeroize::Zeroize, P: Personality> zeroize::Zeroize for Field<T, P> {
    fn zeroize(&mut self) {
        self.modulus.zeroize();
        self.n_prime.zeroize();
        self.r_mod_n.zeroize();
        self.r2_mod_n.zeroize();
    }
}

/// Alias for the Nct variant of [`Field`]. Equivalent to `Field<T, Nct>`
/// (matches the default personality). Provided for symmetry with
/// [`FieldCt`] and to side-step the construction-site type-ambiguity
/// pitfall — `FieldNct::new(modulus)` resolves unambiguously without
/// the type-annotation/turbofish friction of `Field::new(modulus)`.
pub type FieldNct<T> = Field<T, Nct>;

/// Alias for the Ct variant of [`Field`]. Equivalent to `Field<T, Ct>`.
/// Reads naturally at construction sites and sidesteps the type-inference
/// ambiguity that bare `Field::new(modulus)` hits — `FieldCt::new(modulus)`
/// resolves unambiguously because the alias fixes `P = Ct` at the type
/// level. Symmetric with [`FieldNct`].
pub type FieldCt<T> = Field<T, Ct>;

/// A value in `Field<T, P>`, stored implicitly in Montgomery form.
///
/// The `'f` lifetime brand ties this residue to its parent `Field`; the
/// `P` parameter ties it to the parent's algorithm personality. The
/// borrow checker rejects code that uses a residue after its `Field` is
/// dropped, or that mixes residues across personalities. See module docs
/// for the covariance caveat.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Residue<'f, T: MontStorage, P: Personality = Nct> {
    mont: T,
    _brand: PhantomData<&'f ()>,
    _p: PhantomData<fn() -> P>,
}

#[cfg(feature = "zeroize")]
impl<'f, T: MontStorage, P: Personality> zeroize::Zeroize for Residue<'f, T, P> {
    fn zeroize(&mut self) {
        self.mont.zeroize();
    }
}

#[cfg(feature = "zeroize")]
impl<'f, T: MontStorage, P: Personality> Drop for Residue<'f, T, P> {
    fn drop(&mut self) {
        self.mont.zeroize();
    }
}

#[cfg(feature = "zeroize")]
impl<'f, T: MontStorage, P: Personality> zeroize::ZeroizeOnDrop for Residue<'f, T, P> {}

/// Alias for the Nct variant of [`Residue`]. Equivalent to
/// `Residue<'f, T, Nct>`. Symmetric with [`ResidueCt`].
pub type ResidueNct<'f, T> = Residue<'f, T, Nct>;

/// Alias for the Ct variant of [`Residue`]. Equivalent to
/// `Residue<'f, T, Ct>`. Symmetric with [`ResidueNct`].
pub type ResidueCt<'f, T> = Residue<'f, T, Ct>;

// ---------------------------------------------------------------------------
// Shared impls (any P)
// ---------------------------------------------------------------------------

impl<T: MontStorage, P: Personality> Residue<'_, T, P> {
    /// Returns a reference to the underlying Montgomery-form value.
    ///
    /// **Escape hatch.** Intended for downstream specialization layers
    /// (e.g. `Curve25519Field`) that implement fast paths reading the raw
    /// limbs. General consumers should not call this — use the methods on
    /// [`Field`] instead.
    pub fn mont_value(&self) -> &T {
        &self.mont
    }
}

impl<T, P: Personality> Field<T, P> {
    /// Construct a `Field` directly from already-computed Montgomery
    /// parameters. **`const fn` — usable in const initializers.**
    ///
    /// Intended for callers whose modulus is statically known at compile
    /// time (curve constants, PQC parameters, RSA group constants for a
    /// fixed key, etc.) and who want to expose the Field as a `const`
    /// associated item or static, rather than paying the runtime
    /// [`new`](Self::new) precompute on each instantiation.
    ///
    /// **The caller is responsible for the correctness of `n_prime`,
    /// `r_mod_n`, and `r2_mod_n`** — see [`compute_n_prime_newton`],
    /// [`compute_r_mod_n`], and [`compute_r2_mod_n`] for the algorithms.
    /// Those helpers are not `const fn` today (their bodies use trait
    /// method calls on `T`), so const-initializer callers must either
    /// hand-compute the values, use a build script, or — for primitive
    /// integers — compute them in a non-const context once at startup
    /// and cache.
    ///
    /// No invariant checking is performed here. Passing inconsistent
    /// parameters produces a `Field` whose arithmetic methods return
    /// silently incorrect results.
    ///
    /// [`compute_n_prime_newton`]: crate::compute_n_prime_newton
    /// [`compute_r_mod_n`]: crate::compute_r_mod_n
    /// [`compute_r2_mod_n`]: crate::compute_r2_mod_n
    pub const fn from_precomputed(modulus: T, n_prime: T, r_mod_n: T, r2_mod_n: T) -> Self {
        Self {
            modulus,
            n_prime,
            r_mod_n,
            r2_mod_n,
            _p: PhantomData,
        }
    }
}

impl<T, P: Personality> Field<T, P>
where
    T: Copy
        + const_num_traits::Zero
        + const_num_traits::One
        + const_num_traits::WrappingMul<Output = T>
        + const_num_traits::WrappingAdd<Output = T>
        + const_num_traits::WrappingSub<Output = T>
        + MontStorage
        + const_num_traits::WithPrecision,
{
    /// Construct a new `Field` from an already-proven-odd modulus.
    ///
    /// **Infallible.** The `Odd<T>` typestate hoists the "modulus is odd and
    /// nonzero" precondition to the caller's trust boundary — typically a
    /// single `Odd::new(p)?` (or `Odd::new(p).unwrap()` for a const modulus)
    /// at config load. No runtime check inside this constructor, and the
    /// `panic_fmt` symbol that an `unwrap()` on the old `Option` API would
    /// have synthesized stays out of the linked binary on embedded targets
    /// when the boundary check is const-evaluated.
    ///
    /// `Odd<T>` covers both the "non-zero" and "odd" halves (zero is even),
    /// so this also discharges the modulus-nonzero check that [`new`] does.
    ///
    /// [`new`]: Self::new
    pub fn new_odd(modulus: Odd<T>) -> Self
    where
        T: PartialEq
            + PartialOrd
            + const_num_traits::ops::overflowing::OverflowingAdd<Output = T>
            + const_num_traits::BitsPrecision,
    {
        let modulus = modulus.get();
        let w = modulus.bits_precision() as usize;
        let n_prime = compute_n_prime_newton(modulus, w);
        let r_mod_n = compute_r_mod_n(modulus, w);
        let r2_mod_n = compute_r2_mod_n(r_mod_n, modulus, w);
        Self {
            modulus,
            n_prime,
            r_mod_n,
            r2_mod_n,
            _p: PhantomData,
        }
    }

    /// Construct a new `Field` from an already-proven-odd modulus,
    /// using the **constant-time** precompute path.
    ///
    /// Same precompute as [`new_odd`] (Newton's iteration for `N'`,
    /// repeated modular doublings for `R mod N` and `R² mod N`), but
    /// the doubling-and-reduction loop in
    /// [`compute_r_mod_n_ct`](crate::montgomery::compute_r_mod_n_ct)
    /// avoids value-dependent branches on the modulus.
    ///
    /// Use this when `modulus` is secret (e.g. RSA-CRT private primes
    /// `p`, `q`). For public moduli (ed25519 / Curve25519 / krabipqc),
    /// [`new_odd`] is faster and equivalent.
    ///
    /// Cost vs [`new_odd`]: one extra `wrapping_sub` and one
    /// `conditional_select` per modular doubling step (`w` per
    /// precompute call). Negligible against the subsequent field
    /// operations the precompute amortizes.
    ///
    /// [`new_odd`]: Self::new_odd
    pub fn new_odd_ct(modulus: Odd<T>) -> Self
    where
        T: subtle::ConditionallySelectable
            + subtle::ConstantTimeLess
            + const_num_traits::BitsPrecision,
    {
        let modulus = modulus.get();
        let w = modulus.bits_precision() as usize;
        let n_prime = compute_n_prime_newton(modulus, w);
        let r_mod_n = crate::montgomery::compute_r_mod_n_ct(modulus, w);
        let r2_mod_n = crate::montgomery::compute_r2_mod_n_ct(r_mod_n, modulus, w);
        Self {
            modulus,
            n_prime,
            r_mod_n,
            r2_mod_n,
            _p: PhantomData,
        }
    }

    /// Construct a new `Field` over the given (odd, nonzero) `modulus`.
    ///
    /// Returns `None` if `modulus` is zero or even (Montgomery requires odd N).
    /// Thin wrapper around [`new_odd`] that performs the parity proof at
    /// runtime. Prefer [`new_odd`] in panic-sensitive paths so the modulus
    /// proof becomes a one-shot boundary check rather than a returned
    /// `Option<Self>` the caller must `.unwrap()`.
    ///
    /// [`new_odd`]: Self::new_odd
    pub fn new(modulus: T) -> Option<Self>
    where
        T: PartialEq
            + PartialOrd
            + const_num_traits::ops::overflowing::OverflowingAdd<Output = T>
            + Parity
            + const_num_traits::BitsPrecision,
    {
        Odd::new(modulus).map(Self::new_odd)
    }

    /// Returns the modulus by reference.
    ///
    /// Returning `&T` rather than `T` avoids a memcpy of the full modulus
    /// (~256 bytes for a 2048-bit carrier) at the call site. Consumers that
    /// need a `T` by value can copy at the use point.
    pub fn modulus(&self) -> &T {
        &self.modulus
    }

    /// The additive identity (0 in Montgomery form is 0).
    pub fn zero(&self) -> Residue<'_, T, P> {
        Residue {
            // Ring width, not minimal `T::zero()`: a narrow residue would misfire
            // a width-sensitive op (CIOS mul) on a runtime-width carrier. (`one()`
            // is already `r_mod_n`.)
            mont: T::zero_with_precision_of(&self.modulus),
            _brand: PhantomData,
            _p: PhantomData,
        }
    }

    /// The multiplicative identity (1 in Montgomery form is `R mod N`).
    pub fn one(&self) -> Residue<'_, T, P> {
        Residue {
            mont: self.r_mod_n,
            _brand: PhantomData,
            _p: PhantomData,
        }
    }

    /// Reconstruct a [`Residue`] from a raw value already in Montgomery form.
    ///
    /// **Escape hatch.** Intended for downstream specialization layers that
    /// persist or compute Montgomery-form values outside this module and
    /// need to re-attach the brand. The caller must guarantee `mont` is in
    /// `[0, modulus)` and represents some value `x` such that
    /// `mont == x * R mod modulus`.
    pub fn residue_from_mont(&self, mont: T) -> Residue<'_, T, P> {
        Residue {
            // Establish ring width even on this escape hatch: a narrow `mont`
            // (e.g. `T::zero()`) would otherwise be a narrow residue a
            // width-sensitive op could misread, breaking the surface's no-narrow
            // -residue guarantee.
            mont: mont.widen_to_precision_of(&self.modulus),
            _brand: PhantomData,
            _p: PhantomData,
        }
    }
}

// ---------------------------------------------------------------------------
// Nct-only impls — variable-time CIOS with branching finalize
// ---------------------------------------------------------------------------

impl<T> Field<T, Nct>
where
    T: Copy
        + PartialEq
        + PartialOrd
        + const_num_traits::Zero
        + const_num_traits::One
        + const_num_traits::WrappingMul<Output = T>
        + const_num_traits::WrappingAdd<Output = T>
        + const_num_traits::WrappingSub<Output = T>
        + const_num_traits::ops::overflowing::OverflowingAdd<Output = T>
        + Parity
        + crate::NonCt
        + MontStorage
        + const_num_traits::WithPrecision,
{
    /// Convert a raw value `< modulus` (or arbitrary value, which is then
    /// reduced) to Montgomery form. Returns a brand-tagged [`Residue`].
    pub fn reduce(&self, raw: &T) -> Residue<'_, T, Nct>
    where
        T: WideMul,
    {
        let mont = wide_montgomery_mul(*raw, self.r2_mod_n, self.modulus, self.n_prime);
        Residue {
            mont,
            _brand: PhantomData,
            _p: PhantomData,
        }
    }

    /// Convert a [`Residue`] back to its raw `T` representative in `[0, modulus)`.
    #[allow(clippy::wrong_self_convention)]
    pub fn into_raw(&self, r: &Residue<'_, T, Nct>) -> T
    where
        T: WideMul,
    {
        wide_redc(r.mont, T::zero(), self.modulus, self.n_prime)
    }

    /// Modular addition: `(a + b) mod modulus`.
    ///
    /// **The conditional-subtract here is non-negotiable.** Future consumers
    /// with a modulus narrower than `T::BITS` may be tempted to skip the
    /// `wrapping_add` + cond-sub path (since `2 * modulus < 2^T::BITS` for
    /// them, the wraparound never fires). That's a correct optimization, but
    /// it belongs in a specialization layer (e.g. `Curve25519Field` in the
    /// ed25519 crate), not in `modmath::Field`. Patches removing the
    /// wrapping path will break RSA-CRT (full-width modulus, no slack) and
    /// any other consumer at full type width; ed25519 has slack and uses its
    /// own lazy variant in `Curve25519Field`.
    pub fn add(&self, a: &Residue<'_, T, Nct>, b: &Residue<'_, T, Nct>) -> Residue<'_, T, Nct> {
        let mont = crate::add::basic_mod_add_pr(a.mont, b.mont, self.modulus);
        Residue {
            mont,
            _brand: PhantomData,
            _p: PhantomData,
        }
    }

    /// Modular subtraction: `(a - b) mod modulus`.
    ///
    /// Same load-bearing contract as [`add`](Self::add) — the borrow-detect
    /// branch is required at full type width.
    pub fn sub(&self, a: &Residue<'_, T, Nct>, b: &Residue<'_, T, Nct>) -> Residue<'_, T, Nct> {
        let mont = crate::sub::basic_mod_sub_pr(a.mont, b.mont, self.modulus);
        Residue {
            mont,
            _brand: PhantomData,
            _p: PhantomData,
        }
    }

    /// Modular multiplication via CIOS Montgomery multiplication.
    ///
    /// CIOS interleaves multiplication and reduction in one pass (~2N² + N
    /// limb mults vs ~3N² for separate wide-mul + REDC), which dominates the
    /// inner-loop cost on constrained cores. The functional output is
    /// identical to `wide_montgomery_mul`.
    ///
    /// Marked `#[inline]` deliberately: this is the documented inner-loop
    /// wrapper for Montgomery exponentiation, the body is a single trait
    /// method call, and skipping it across crate boundaries costs ~250
    /// cycles per call under `opt-level="z"` on Cortex-M. Not blanket cargo
    /// culting — surgical on the actual hot path.
    #[inline]
    pub fn mul(&self, a: &Residue<'_, T, Nct>, b: &Residue<'_, T, Nct>) -> Residue<'_, T, Nct>
    where
        T: CiosMontMul,
    {
        let mont = CiosMontMul::cios_mont_mul(&a.mont, &b.mont, &self.modulus, &self.n_prime);
        Residue {
            mont,
            _brand: PhantomData,
            _p: PhantomData,
        }
    }

    /// In-place `(a + b) mod modulus`, written to `out`.
    ///
    /// Same math as [`add`](Self::add). Under the `zeroize` feature every
    /// `Residue` carries drop glue, which pins each returned temporary in its
    /// own stack slot, so a long chain of by-value ops (e.g. RCB complete
    /// addition) grows the frame by one residue per op. Cycling a fixed set
    /// of buffers through the `_into` forms caps it at the buffer count.
    /// `out` can't alias `a` or `b`; the borrow checker rejects it.
    pub fn add_into<'f>(
        &'f self,
        out: &mut Residue<'f, T, Nct>,
        a: &Residue<'f, T, Nct>,
        b: &Residue<'f, T, Nct>,
    ) {
        out.mont = crate::add::basic_mod_add_pr(a.mont, b.mont, self.modulus);
    }

    /// In-place `(a - b) mod modulus`, written to `out`. See
    /// [`add_into`](Self::add_into) for when the `_into` form pays off.
    pub fn sub_into<'f>(
        &'f self,
        out: &mut Residue<'f, T, Nct>,
        a: &Residue<'f, T, Nct>,
        b: &Residue<'f, T, Nct>,
    ) {
        out.mont = crate::sub::basic_mod_sub_pr(a.mont, b.mont, self.modulus);
    }

    /// In-place CIOS Montgomery multiplication, written to `out`. See
    /// [`add_into`](Self::add_into) for when the `_into` form pays off.
    #[inline]
    pub fn mul_into<'f>(
        &'f self,
        out: &mut Residue<'f, T, Nct>,
        a: &Residue<'f, T, Nct>,
        b: &Residue<'f, T, Nct>,
    ) where
        T: CiosMontMul,
    {
        out.mont = CiosMontMul::cios_mont_mul(&a.mont, &b.mont, &self.modulus, &self.n_prime);
    }

    /// Modular exponentiation via square-and-multiply.
    ///
    /// `base` is taken as a [`Residue`] (already in Montgomery form); `exp`
    /// is a raw `T`. The result is a [`Residue`] in Montgomery form.
    ///
    /// **Variable-time in `exp`.** The loop iterates `bit_length(exp)` times
    /// and branches on each bit. Do not call with a secret `exp` — use the
    /// Ct-variant `Field<T, Ct>::exp` instead.
    pub fn exp(&self, base: &Residue<'_, T, Nct>, exp: &T) -> Residue<'_, T, Nct>
    where
        T: CiosMontMul + core::ops::ShrAssign<usize>,
    {
        let mut result = self.r_mod_n;
        let mut base_var = base.mont;
        let mut exp_val = *exp;
        while exp_val > T::zero() {
            if exp_val.is_odd() {
                result =
                    CiosMontMul::cios_mont_mul(&result, &base_var, &self.modulus, &self.n_prime);
            }
            exp_val >>= 1;
            if exp_val > T::zero() {
                base_var =
                    CiosMontMul::cios_mont_mul(&base_var, &base_var, &self.modulus, &self.n_prime);
            }
        }
        Residue {
            mont: result,
            _brand: PhantomData,
            _p: PhantomData,
        }
    }

    /// Wide multiply-accumulate: `(acc.0, acc.1) += a.mont * b.mont`.
    ///
    /// Brand-tagged wrapper around [`wide_montgomery_mul_acc`]. Pair
    /// with [`Field::wide_redc`] to close the accumulator after a fused
    /// inner-product loop. See the free-function for the `N ≤ R/q`
    /// bound contract.
    pub fn mul_acc(&self, acc: (T, T), a: &Residue<'_, T, Nct>, b: &Residue<'_, T, Nct>) -> (T, T)
    where
        T: WideMul,
    {
        wide_montgomery_mul_acc(acc.0, acc.1, a.mont, b.mont)
    }

    /// Close a wide accumulator into a brand-tagged [`Residue`].
    pub fn wide_redc(&self, acc: (T, T)) -> Residue<'_, T, Nct>
    where
        T: WideMul,
    {
        let mont = wide_redc(acc.0, acc.1, self.modulus, self.n_prime);
        Residue {
            mont,
            _brand: PhantomData,
            _p: PhantomData,
        }
    }

    /// Modular inverse via Fermat's little theorem: `a^(modulus − 2)`.
    ///
    /// **Requires `modulus` to be prime.** Variable-time over the bits
    /// of `modulus − 2`. Returns `None` when `a` is the zero residue.
    pub fn inv_fermat(&self, a: &Residue<'_, T, Nct>) -> Option<Residue<'_, T, Nct>>
    where
        T: CiosMontMul + core::ops::ShrAssign<usize>,
    {
        if a.mont == T::zero() {
            return None;
        }
        let two = T::one().wrapping_add(T::one());
        let exp_val = self.modulus.wrapping_sub(two);
        Some(self.exp(a, &exp_val))
    }

    /// Modular inverse via extended Euclidean GCD on the raw Mont
    /// value, then rebrand to Mont form via two Mont multiplies by
    /// `R^2 mod N`.
    ///
    /// Works for any odd modulus (composite is fine). Variable-time —
    /// do not call with secret inputs; use [`Self::inv_fermat`] for CT
    /// paths. Returns `None` when `a` is not coprime to modulus.
    pub fn inv_eea(&self, a: &Residue<'_, T, Nct>) -> Option<Residue<'_, T, Nct>>
    where
        T: WideMul
            + core::ops::Div<Output = T>
            + const_num_traits::ops::overflowing::OverflowingAdd<Output = T>
            + core::ops::Sub<Output = T>
            + const_num_traits::ops::overflowing::OverflowingMul<Output = T>,
    {
        if a.mont == T::zero() {
            return None;
        }
        let raw_inv = crate::inv::basic_mod_inv(a.mont, self.modulus)?;
        // raw_inv = (a*R)^{-1} = a^{-1} * R^{-1} (residue form).
        // Two Mont mults by R^2 lift it back to a^{-1} * R = Mont(a^{-1}).
        let step1 = wide_montgomery_mul(raw_inv, self.r2_mod_n, self.modulus, self.n_prime);
        let mont = wide_montgomery_mul(step1, self.r2_mod_n, self.modulus, self.n_prime);
        Some(Residue {
            mont,
            _brand: PhantomData,
            _p: PhantomData,
        })
    }
}

// ---------------------------------------------------------------------------
// Ct-only impls — CT CIOS with conditional-select finalize
// ---------------------------------------------------------------------------

impl<'f, T> Residue<'f, T, Ct>
where
    T: subtle::ConditionallySelectable + MontStorage,
{
    /// Conditionally swap two residues in constant time.
    ///
    /// If `choice` is set, `a` and `b` exchange Montgomery-form values;
    /// otherwise both are left unchanged. The operation is branchless.
    ///
    /// This is the primitive used by Montgomery ladders (x25519 scalar
    /// multiplication, RSA blinded exponentiation). It is the **only**
    /// residue swap that should appear in such a ladder; `std::mem::swap`
    /// is not guaranteed to be branchless.
    pub fn cswap(choice: subtle::Choice, a: &mut Self, b: &mut Self) {
        T::conditional_swap(&mut a.mont, &mut b.mont, choice);
    }
}

impl<'f, T> Residue<'f, T, Ct>
where
    T: subtle::ConstantTimeEq + MontStorage,
{
    /// Constant-time equality on the underlying Montgomery values.
    ///
    /// Use in place of derived `PartialEq` on Ct paths where the
    /// equality outcome must not leak through timing (ML-KEM
    /// decapsulation tag check, ed25519 signature verification).
    pub fn ct_eq(&self, other: &Self) -> subtle::Choice {
        self.mont.ct_eq(&other.mont)
    }
}

/// Out of line so a multi-limb carrier's add, and any branch the compiler
/// makes of its carries, stays out of the exponentiation loop: a branch
/// counter over `exp` can't tell it from a branch on the exponent. The
/// mask is public.
#[inline(never)]
fn double_mask<T: const_num_traits::WrappingAdd<Output = T> + Copy>(mask: T) -> T {
    mask.wrapping_add(mask)
}

impl<T> Field<T, Ct>
where
    T: Copy
        + PartialEq
        + const_num_traits::Zero
        + const_num_traits::One
        + const_num_traits::WrappingMul<Output = T>
        + const_num_traits::WrappingAdd<Output = T>
        + const_num_traits::WrappingSub<Output = T>
        + MontStorage
        + const_num_traits::WithPrecision,
{
    /// Construct a `Field<T, Ct>` from a **secret** modulus without a
    /// value-dependent branch on the parity check.
    ///
    /// `Odd::new_ct` performs the parity check via [`CtParity`], producing a
    /// masked [`subtle::CtOption`] rather than a control-flow branch. The
    /// precompute (`compute_n_prime_newton`, `compute_r_mod_n`,
    /// `compute_r2_mod_n`) runs unconditionally — its inputs are the secret
    /// modulus's value, but the operations are constant-time word arithmetic
    /// over the existing CT trait surface, and the `CtOption` wrapper
    /// branchlessly masks the result if the modulus turned out to be even.
    ///
    /// Intended for the **RSA-CRT private-key path** where `p` and `q` are
    /// secret primes. Public-modulus / verify-side callers should use
    /// [`Field::new_odd`] instead — the secret-aware code path is strictly
    /// more expensive on platforms with branch prediction.
    ///
    /// Collapses the boundary check at the consumer:
    ///
    /// ```ignore
    /// // Old shape, panics on a secret-derived branch:
    /// let field = Field::<_, Ct>::new(secret_p).expect("p is odd prime");
    ///
    /// // New shape, masked:
    /// let field = Field::<_, Ct>::try_new_odd_ct(secret_p);
    /// let result = field.map(|f| /* CT-sensitive ops */ );
    /// ```
    ///
    /// [`CtParity`]: const_num_traits::CtParity
    pub fn try_new_odd_ct(modulus: T) -> subtle::CtOption<Self>
    where
        T: const_num_traits::CtParity
            + subtle::ConditionallySelectable
            + subtle::ConstantTimeLess
            + const_num_traits::BitsPrecision,
    {
        // Mask the parity check (no branch on the secret modulus). The
        // precompute below uses the CT path ([`Self::new_odd_ct`]) so
        // no value-dependent branches on the modulus value either —
        // every step is `subtle::Choice`-masked. `CtOption::new(_,
        // choice)` discards the result via the standard masked-`Some`
        // pattern if the modulus turned out to be even.
        let is_odd = modulus.ct_is_odd();
        // SAFETY: when `is_odd` is unset the wrapped `Odd` proof carries a
        // false predicate, but the resulting `Field` is unreachable through
        // the `CtOption` mask. No body downstream consumes the proof except
        // via the masked output.
        let proof = unsafe { Odd::new_unchecked(modulus) };
        let field = Self::new_odd_ct(proof);
        subtle::CtOption::new(field, is_odd)
    }

    /// Convert a raw value to Montgomery form. Constant-time finalize.
    pub fn reduce(&self, raw: &T) -> Residue<'_, T, Ct>
    where
        T: WideMul
            + subtle::ConditionallySelectable
            + subtle::ConstantTimeLess
            + const_num_traits::CtIsZero,
    {
        let mont = wide_montgomery_mul_ct(*raw, self.r2_mod_n, self.modulus, self.n_prime);
        Residue {
            mont,
            _brand: PhantomData,
            _p: PhantomData,
        }
    }

    /// Convert a [`Residue`] back to raw form. Constant-time finalize.
    #[allow(clippy::wrong_self_convention)]
    pub fn into_raw(&self, r: &Residue<'_, T, Ct>) -> T
    where
        T: WideMul
            + subtle::ConditionallySelectable
            + subtle::ConstantTimeLess
            + const_num_traits::CtIsZero,
    {
        wide_redc_ct(r.mont, T::zero(), self.modulus, self.n_prime)
    }

    /// Modular addition — constant-time finalize.
    ///
    /// See `Field<T, Nct>::add` for the load-bearing comment about why the
    /// wrapping cond-sub path is non-negotiable.
    pub fn add(&self, a: &Residue<'_, T, Ct>, b: &Residue<'_, T, Ct>) -> Residue<'_, T, Ct>
    where
        T: subtle::ConditionallySelectable + subtle::ConstantTimeLess,
    {
        let mont = self.add_mont(&a.mont, &b.mont);
        Residue {
            mont,
            _brand: PhantomData,
            _p: PhantomData,
        }
    }

    // `add` and `add_into` share this kernel so the two forms can't drift
    // apart in their constant-time finalize.
    #[inline(always)]
    fn add_mont(&self, a: &T, b: &T) -> T
    where
        T: subtle::ConditionallySelectable + subtle::ConstantTimeLess,
    {
        let sum = a.wrapping_add(*b);
        let sub = sum.wrapping_sub(self.modulus);
        // For reduced b, sub is a - (modulus - b) modulo 2^w.
        // The amount subtracted is positive, so sub < a exactly when
        // a + b >= modulus, even if the addition wrapped.
        let needs_sub = sub.ct_lt(a);
        T::conditional_select(&sum, &sub, needs_sub)
    }

    // Shared by `sub` and `sub_into`, as with `add_mont`.
    #[inline(always)]
    fn sub_mont(&self, a: &T, b: &T) -> T
    where
        T: subtle::ConditionallySelectable + subtle::ConstantTimeLess,
    {
        let diff = a.wrapping_sub(*b);
        let corrected = diff.wrapping_add(self.modulus);
        // borrow == (a < b)
        let borrow = a.ct_lt(b);
        T::conditional_select(&diff, &corrected, borrow)
    }

    /// Modular subtraction — constant-time finalize.
    ///
    /// Same contract as `Field<T, Nct>::sub`.
    pub fn sub(&self, a: &Residue<'_, T, Ct>, b: &Residue<'_, T, Ct>) -> Residue<'_, T, Ct>
    where
        T: subtle::ConditionallySelectable + subtle::ConstantTimeLess,
    {
        let mont = self.sub_mont(&a.mont, &b.mont);
        Residue {
            mont,
            _brand: PhantomData,
            _p: PhantomData,
        }
    }

    /// Modular multiplication via CIOS — constant-time finalize.
    ///
    /// See `Field<T, Nct>::mul` for the rationale on CIOS vs. wide-REDC and
    /// the `#[inline]` justification.
    #[inline]
    pub fn mul(&self, a: &Residue<'_, T, Ct>, b: &Residue<'_, T, Ct>) -> Residue<'_, T, Ct>
    where
        T: CiosMontMulCt,
    {
        let mont = CiosMontMulCt::cios_mont_mul_ct(&a.mont, &b.mont, &self.modulus, &self.n_prime);
        Residue {
            mont,
            _brand: PhantomData,
            _p: PhantomData,
        }
    }

    /// In-place `(a + b) mod modulus`, written to `out` — constant-time
    /// finalize.
    ///
    /// Same math as [`add`](Self::add). See `Field<T, Nct>::add_into` for
    /// when the `_into` form pays off.
    pub fn add_into<'f>(
        &'f self,
        out: &mut Residue<'f, T, Ct>,
        a: &Residue<'f, T, Ct>,
        b: &Residue<'f, T, Ct>,
    ) where
        T: subtle::ConditionallySelectable + subtle::ConstantTimeLess,
    {
        out.mont = self.add_mont(&a.mont, &b.mont);
    }

    /// In-place `(a - b) mod modulus`, written to `out` — constant-time
    /// finalize. See `Field<T, Nct>::add_into` for when the `_into` form
    /// pays off.
    pub fn sub_into<'f>(
        &'f self,
        out: &mut Residue<'f, T, Ct>,
        a: &Residue<'f, T, Ct>,
        b: &Residue<'f, T, Ct>,
    ) where
        T: subtle::ConditionallySelectable + subtle::ConstantTimeLess,
    {
        out.mont = self.sub_mont(&a.mont, &b.mont);
    }

    /// In-place CIOS Montgomery multiplication, written to `out` —
    /// constant-time finalize. See `Field<T, Nct>::add_into` for when the
    /// `_into` form pays off.
    #[inline]
    pub fn mul_into<'f>(
        &'f self,
        out: &mut Residue<'f, T, Ct>,
        a: &Residue<'f, T, Ct>,
        b: &Residue<'f, T, Ct>,
    ) where
        T: CiosMontMulCt,
    {
        out.mont = CiosMontMulCt::cios_mont_mul_ct(&a.mont, &b.mont, &self.modulus, &self.n_prime);
    }

    /// Modular exponentiation — constant-time over `exp`.
    ///
    /// Uses right-to-left binary exponentiation over
    /// `max(exp.bits_precision(), modulus.bits_precision())` bits — at least the
    /// modulus width, both public shapes. The modulus floor matters on a
    /// runtime-width carrier (`HeaplessBigInt`), where a value's `bits_precision`
    /// tracks its length: without it a narrow secret exponent would shorten the
    /// loop and leak its magnitude. Both square and multiply run every iteration
    /// and the result is selected branchlessly, so the loop count and
    /// per-iteration timing depend only on public widths, not the secret value.
    pub fn exp(&self, base: &Residue<'_, T, Ct>, exp: &T) -> Residue<'_, T, Ct>
    where
        T: CiosMontMulCt
            + const_num_traits::CtIsZero
            + subtle::ConditionallySelectable
            + core::ops::BitAnd<Output = T>
            + const_num_traits::BitsPrecision,
    {
        // Floor at the modulus width so a narrow secret exponent on a
        // runtime-width carrier can't shorten the loop (a timing leak).
        let w = exp.bits_precision().max(self.modulus.bits_precision());
        // The mask must span the full loop even on runtime-width carriers.
        let mut mask = T::one_with_precision(w);
        let mut power = base.mont;
        let mut result = self.r_mod_n;

        for _ in 0..w {
            // At bit i, power is base^(2^i). Advance the public mask by
            // doubling it instead of shifting the entire secret exponent.
            let multiplied =
                CiosMontMulCt::cios_mont_mul_ct(&result, &power, &self.modulus, &self.n_prime);
            let choice = !(*exp & mask).ct_is_zero();
            result = T::conditional_select(&result, &multiplied, choice);
            power = CiosMontMulCt::cios_mont_mul_ct(&power, &power, &self.modulus, &self.n_prime);
            mask = double_mask(mask);
        }
        Residue {
            mont: result,
            _brand: PhantomData,
            _p: PhantomData,
        }
    }

    /// Modular exponentiation — constant-time over the base, **variable-time
    /// over the exponent**. Use when the exponent is public.
    ///
    /// This is the right primitive for several common cryptographic shapes:
    ///
    /// - **RSA encrypt / verify** — `m^e mod n` with the secret message `m`
    ///   and the public exponent `e` (typically 65537). Saves `bit_length(T)
    ///   - bit_length(e)` squarings vs. the fixed-iteration [`exp`](Self::exp),
    ///   which is ~2031 squarings at 2048-bit modulus when `e = 65537`.
    /// - **Curve25519 Fermat inverse** — `a^(p-2) mod p` where `p - 2` is the
    ///   curve constant `2^255 - 21`. The exponent is public; the base is
    ///   the secret intermediate `Z`. Skip-on-zero square-and-multiply
    ///   matches the ~252-of-255 bits set without spending the per-bit
    ///   `conditional_select` cost of the fixed-iteration [`exp`](Self::exp).
    /// - **Curve25519 square root** — `a^((p+3)/8) mod p`, same shape.
    ///
    /// The squarings and multiplications themselves go through CT primitives
    /// ([`cios_montgomery_mul_ct`](crate::montgomery::cios::cios_montgomery_mul_ct)),
    /// so the
    /// base and intermediate Montgomery values do not leak through timing.
    /// What DOES leak is the bit pattern of `exp` — which is fine by
    /// construction: the caller asserts the exponent is public.
    ///
    /// **Do not call with a secret exponent.** Use [`exp`](Self::exp)
    /// instead, which uses a fixed iteration count.
    pub fn exp_public_exp(&self, base: &Residue<'_, T, Ct>, exp: &T) -> Residue<'_, T, Ct>
    where
        T: CiosMontMulCt + core::ops::BitAnd<Output = T> + const_num_traits::BitsPrecision,
    {
        let w = exp.bits_precision();
        let zero = T::zero();
        // Right-to-left over a doubling mask, so no step shifts the full
        // exponent. Clearing each used bit from `rest` stops the loop at the
        // top set bit: `bit_length(exp) - 1` squarings and
        // `popcount(exp) - 1` multiplications. Branching here leaks only the
        // bit pattern of `exp`, which the caller asserts is public.
        let mut mask = T::one_with_precision(w);
        let mut rest = *exp;
        let mut power = base.mont;
        let mut result: Option<T> = None;
        while rest != zero {
            if (rest & mask) != zero {
                result = Some(match result {
                    None => power,
                    Some(r) => {
                        CiosMontMulCt::cios_mont_mul_ct(&r, &power, &self.modulus, &self.n_prime)
                    }
                });
                rest = rest.wrapping_sub(mask);
                if rest == zero {
                    break;
                }
            }
            power = CiosMontMulCt::cios_mont_mul_ct(&power, &power, &self.modulus, &self.n_prime);
            mask = mask.wrapping_add(mask);
        }

        Residue {
            // exp == 0 leaves `result` unset: base^0 is 1 in Montgomery form.
            mont: result.unwrap_or(self.r_mod_n),
            _brand: PhantomData,
            _p: PhantomData,
        }
    }

    /// Wide multiply-accumulate (CT carry).
    ///
    /// Brand-tagged wrapper around [`wide_montgomery_mul_acc_ct`]. Pair
    /// with [`Field::wide_redc`] (CT variant) to close the accumulator.
    /// See the free-function for the `N ≤ R/q` bound contract.
    pub fn mul_acc(&self, acc: (T, T), a: &Residue<'_, T, Ct>, b: &Residue<'_, T, Ct>) -> (T, T)
    where
        T: WideMul + subtle::ConditionallySelectable + subtle::ConstantTimeLess,
    {
        wide_montgomery_mul_acc_ct(acc.0, acc.1, a.mont, b.mont)
    }

    /// Close a wide accumulator (CT finalize) into a brand-tagged
    /// [`Residue`].
    pub fn wide_redc(&self, acc: (T, T)) -> Residue<'_, T, Ct>
    where
        T: WideMul
            + subtle::ConditionallySelectable
            + subtle::ConstantTimeLess
            + const_num_traits::CtIsZero,
    {
        let mont = wide_redc_ct(acc.0, acc.1, self.modulus, self.n_prime);
        Residue {
            mont,
            _brand: PhantomData,
            _p: PhantomData,
        }
    }

    /// Modular inverse via Fermat using `a^(modulus − 2)`.
    ///
    /// **Requires `modulus` to be prime.** Constant-time over `a`'s
    /// bits and zero-ness via the fixed-iteration loop in
    /// [`Self::exp`]. The loop count is the exponent's declared width
    /// (`(modulus - 2).bits_precision()`, a public shape), not
    /// `modulus - 2`'s significant bit count or `a`'s value. Returns
    /// `CtOption::None`-masked for the zero residue.
    ///
    /// Cost: one exponentiation over the exponent's declared width (e.g.
    /// 256 square-and-multiply iterations for a 256-bit field over a
    /// Curve25519 scalar field), regardless of whether `modulus - 2`'s
    /// significant bits fill that width. For composite moduli (RSA
    /// `n = p·q`) where Fermat doesn't apply, use
    /// [`Self::inv_safegcd_ct`] instead.
    pub fn inv_fermat(&self, a: &Residue<'_, T, Ct>) -> subtle::CtOption<Residue<'_, T, Ct>>
    where
        T: CiosMontMulCt
            + const_num_traits::CtIsZero
            + subtle::ConditionallySelectable
            + core::ops::BitAnd<Output = T>
            + const_num_traits::BitsPrecision,
    {
        let a_is_nonzero = !a.mont.ct_is_zero();
        let two = T::one().wrapping_add(T::one());
        let exp_val = self.modulus.wrapping_sub(two);
        let result = self.exp(a, &exp_val);
        subtle::CtOption::new(result, a_is_nonzero)
    }

    /// Constant-time modular inverse via Bernstein-Yang divsteps.
    /// **Works for any modulus** — composite (RSA `n = p·q`) or prime —
    /// unlike [`inv_fermat`] which assumes a prime modulus.
    ///
    /// Returns `CtOption::None` masked when `gcd(value, modulus) != 1`
    /// (no inverse exists). Failure timing is independent of input
    /// magnitudes.
    ///
    /// The modulus may occupy the full carrier width (MSB set in
    /// `T`) — a 2048-bit RSA modulus works in an exact 2048-bit
    /// carrier. The algorithm's signed intermediates are carried in
    /// an internally widened representation, so no headroom bit is
    /// required of `T`.
    ///
    /// Used by RSA private-key blinding, where the modulus is the
    /// composite `n = p·q` and Fermat's little theorem doesn't apply.
    /// See the `inv::safegcd` module source for the algorithm and
    /// full precondition list.
    ///
    /// [`inv_fermat`]: Self::inv_fermat
    pub fn inv_safegcd_ct(&self, a: &Residue<'_, T, Ct>) -> subtle::CtOption<Residue<'_, T, Ct>>
    where
        T: WideMul
            + subtle::ConditionallySelectable
            + subtle::ConstantTimeLess
            + const_num_traits::CtIsZero
            + modmath_cios::CiosRowOps
            + core::ops::Shr<usize, Output = T>
            + core::ops::BitOr<Output = T>,
        <T as modmath_cios::CiosRowOps>::Word: const_num_traits::CtParity,
    {
        // The value in the Residue is in Montgomery form. To get the
        // Montgomery form of the inverse:
        //   a.mont           = value · R mod n
        //   raw_inv          = safegcd(a.mont, n) = a.mont⁻¹ mod n
        //                    = (value · R)⁻¹ mod n
        //                    = value⁻¹ · R⁻¹ mod n
        //   wanted: inv.mont = value⁻¹ · R mod n
        //                    = raw_inv · R² mod n
        // Computing raw_inv · R² mod n via Mont multiplications requires
        // **two** multiplications by R², not one:
        //   m1 = REDC(raw_inv · R²) = raw_inv · R mod n  (= value⁻¹ raw)
        //   m2 = REDC(m1 · R²)      = m1 · R mod n       (= value⁻¹ · R = inv.mont)
        // The first multiplication "converts raw_inv into something that
        // multiplied by R again gives the desired Mont form". The
        // second multiplication does that final · R step. Equivalent
        // to one multiplication by R³, but we only have R² cached.
        let inv_raw = crate::inv::safegcd::safegcd_inv_ct(&a.mont, &self.modulus);
        // Extract the raw inverse, defaulting to zero when safegcd
        // reports `None`. The two REDCs run unconditionally on the
        // extracted value — under the CtOption mask any garbage they
        // produce on the failure path is discarded.
        let inv_exists = inv_raw.is_some();
        let raw_inv = inv_raw.unwrap_or(T::zero());
        let m1 = wide_montgomery_mul_ct(raw_inv, self.r2_mod_n, self.modulus, self.n_prime);
        let mont = wide_montgomery_mul_ct(m1, self.r2_mod_n, self.modulus, self.n_prime);
        let residue = Residue {
            mont,
            _brand: PhantomData,
            _p: PhantomData,
        };
        subtle::CtOption::new(residue, inv_exists)
    }
}

// ---------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------

// `Field<T, P>` splits its arithmetic across two per-personality inherent impls,
// so code that runs one algorithm over *either* personality has no generic
// method surface. `FieldOps` provides it, impl'd on a `FieldView` wrapper rather
// than directly on `Field`: a direct `impl FieldOps for Field<T, Nct>` makes the
// forwarding `self.mul(..)` re-dispatch to the trait method (inherent priority
// does not win when the trait is impl'd on the same type), infinitely recursing.
// The wrapper's `self.0.mul(..)` targets `Field` (no `FieldOps` on it), so it
// resolves to the inherent method.

/// Personality-generic view of a Montgomery [`Field`]'s operation surface.
/// `inv_fermat` normalizes the Ct field's `CtOption` to `Option` (verify inputs
/// are public, so the branch leaks nothing). The residue carries ring-width as a
/// type invariant, so a reducer written against this surface cannot inject a
/// narrow value into a ring computation.
pub trait FieldOps {
    type Backend;
    type Residue<'f>: Clone + PartialEq
    where
        Self: 'f;

    fn reduce<'f>(&'f self, raw: &Self::Backend) -> Self::Residue<'f>;
    fn mul<'f>(&'f self, a: &Self::Residue<'f>, b: &Self::Residue<'f>) -> Self::Residue<'f>;
    fn add<'f>(&'f self, a: &Self::Residue<'f>, b: &Self::Residue<'f>) -> Self::Residue<'f>;
    fn sub<'f>(&'f self, a: &Self::Residue<'f>, b: &Self::Residue<'f>) -> Self::Residue<'f>;
    /// The exponent is a **magnitude** (consumed as bits by square-and-multiply),
    /// so it stays a raw `Backend`, not a residue.
    fn exp<'f>(&'f self, base: &Self::Residue<'f>, e: &Self::Backend) -> Self::Residue<'f>;
    /// General modular inverse — correct for any modulus, prime or composite.
    /// Every backend uses a general algorithm (extended Euclid on Nct, safegcd
    /// on Ct); the prime-only Fermat fast path is *not* used here (it would
    /// return a wrong value for composite moduli). Callers that know the modulus
    /// is prime and want Fermat inversion use the inherent
    /// [`Field::inv_fermat`].
    ///
    /// **CT contract.** The returned *value* is computed under the backend's
    /// personality (constant-time on a `Ct` backend). The `Option` itself is
    /// **not** constant-time: `None` is observable and means the operand is
    /// non-invertible (`≡ 0`, or shares a factor with a composite modulus) — a
    /// negligible-probability event callers already handle by resampling (e.g.
    /// an ECDSA nonce). A caller that must not branch even on that bit uses the
    /// inherent `Ct` inverse ([`Field::inv_safegcd_ct`]), which returns a masked
    /// [`subtle::CtOption`] and never collapses the existence flag.
    fn inv<'f>(&'f self, a: &Self::Residue<'f>) -> Option<Self::Residue<'f>>;
    fn one(&self) -> Self::Residue<'_>;
    fn zero(&self) -> Self::Residue<'_>;
    /// Converts the *residue* out of the field (not `self`), mirroring
    /// [`Field::into_raw`]; the `&self` receiver is the field.
    #[allow(clippy::wrong_self_convention)]
    fn into_raw(&self, a: &Self::Residue<'_>) -> Self::Backend;
    fn modulus(&self) -> &Self::Backend;
}

/// The `Backend -> Field` selector: given a modulus, build the personality-keyed
/// field for it. Consumers bound on `T: FieldFor` write verify code once.
pub trait FieldFor: Sized {
    type Field: FieldOps<Backend = Self>;
    fn field(modulus: Self) -> Option<Self::Field>;
}

/// Wrapper owning a [`Field`], so `FieldOps` is impl'd on *it* (not on `Field`
/// directly) — the indirection that dodges the trait-shadows-inherent recursion.
#[derive(Clone, Debug)]
pub struct FieldView<T, P: Personality>(pub Field<T, P>);

impl<T> FieldOps for FieldView<T, Nct>
where
    T: MontStorage
        + WideMul
        + CiosMontMul
        + const_num_traits::HasPersonality<P = Nct>
        + const_num_traits::One
        + const_num_traits::Zero
        + Copy
        + PartialEq
        + PartialOrd
        + crate::parity::Parity
        + const_num_traits::WithPrecision
        + core::ops::ShrAssign<usize>
        + core::ops::Div<Output = T>
        + core::ops::Sub<Output = T>
        + const_num_traits::ops::overflowing::OverflowingAdd<Output = T>
        + const_num_traits::ops::overflowing::OverflowingMul<Output = T>
        + const_num_traits::WrappingAdd<Output = T>
        + const_num_traits::WrappingMul<Output = T>
        + const_num_traits::WrappingSub<Output = T>,
{
    type Backend = T;
    type Residue<'f>
        = Residue<'f, T, Nct>
    where
        Self: 'f;

    fn reduce<'f>(&'f self, raw: &T) -> Residue<'f, T, Nct> {
        self.0.reduce(raw)
    }
    fn mul<'f>(&'f self, a: &Residue<'f, T, Nct>, b: &Residue<'f, T, Nct>) -> Residue<'f, T, Nct> {
        self.0.mul(a, b)
    }
    fn add<'f>(&'f self, a: &Residue<'f, T, Nct>, b: &Residue<'f, T, Nct>) -> Residue<'f, T, Nct> {
        self.0.add(a, b)
    }
    fn sub<'f>(&'f self, a: &Residue<'f, T, Nct>, b: &Residue<'f, T, Nct>) -> Residue<'f, T, Nct> {
        self.0.sub(a, b)
    }
    fn exp<'f>(&'f self, base: &Residue<'f, T, Nct>, e: &T) -> Residue<'f, T, Nct> {
        self.0.exp(base, e)
    }
    fn inv<'f>(&'f self, a: &Residue<'f, T, Nct>) -> Option<Residue<'f, T, Nct>> {
        // EEA, not Fermat: `inv` is a general (composite-correct) inverse; the
        // prime-only Fermat fast path stays the inherent `Field::inv_fermat`.
        self.0.inv_eea(a)
    }
    fn one(&self) -> Residue<'_, T, Nct> {
        self.0.one()
    }
    fn zero(&self) -> Residue<'_, T, Nct> {
        self.0.zero()
    }
    fn into_raw(&self, a: &Residue<'_, T, Nct>) -> T {
        self.0.into_raw(a)
    }
    fn modulus(&self) -> &T {
        self.0.modulus()
    }
}

impl<T> FieldOps for FieldView<T, Ct>
where
    T: MontStorage
        + WideMul
        + CiosMontMulCt
        + const_num_traits::HasPersonality<P = Ct>
        + const_num_traits::One
        + const_num_traits::Zero
        + Copy
        + PartialEq
        + PartialOrd
        + const_num_traits::WithPrecision
        + const_num_traits::CtIsZero
        + const_num_traits::BitsPrecision
        + subtle::ConditionallySelectable
        + subtle::ConstantTimeEq
        + subtle::ConstantTimeLess
        + core::ops::ShrAssign<usize>
        + core::ops::Shr<usize, Output = T>
        + core::ops::BitAnd<Output = T>
        + const_num_traits::WrappingAdd<Output = T>
        + const_num_traits::WrappingMul<Output = T>
        + const_num_traits::WrappingSub<Output = T>
        // `inv` routes to `inv_safegcd_ct` (composite-correct CT inverse).
        + core::ops::BitOr<Output = T>,
    <T as modmath_cios::CiosRowOps>::Word: const_num_traits::CtParity,
{
    type Backend = T;
    type Residue<'f>
        = Residue<'f, T, Ct>
    where
        Self: 'f;

    fn reduce<'f>(&'f self, raw: &T) -> Residue<'f, T, Ct> {
        self.0.reduce(raw)
    }
    fn mul<'f>(&'f self, a: &Residue<'f, T, Ct>, b: &Residue<'f, T, Ct>) -> Residue<'f, T, Ct> {
        self.0.mul(a, b)
    }
    fn add<'f>(&'f self, a: &Residue<'f, T, Ct>, b: &Residue<'f, T, Ct>) -> Residue<'f, T, Ct> {
        self.0.add(a, b)
    }
    fn sub<'f>(&'f self, a: &Residue<'f, T, Ct>, b: &Residue<'f, T, Ct>) -> Residue<'f, T, Ct> {
        self.0.sub(a, b)
    }
    fn exp<'f>(&'f self, base: &Residue<'f, T, Ct>, e: &T) -> Residue<'f, T, Ct> {
        self.0.exp(base, e)
    }
    fn inv<'f>(&'f self, a: &Residue<'f, T, Ct>) -> Option<Residue<'f, T, Ct>> {
        // safegcd, not Fermat: the CT general (composite-correct) inverse.
        // Collapses the CtOption existence bit per the trait's CT contract
        // (value stays CT); callers needing the masked bit use the inherent
        // `Field::inv_safegcd_ct`.
        self.0.inv_safegcd_ct(a).into_option()
    }
    fn one(&self) -> Residue<'_, T, Ct> {
        self.0.one()
    }
    fn zero(&self) -> Residue<'_, T, Ct> {
        self.0.zero()
    }
    fn into_raw(&self, a: &Residue<'_, T, Ct>) -> T {
        self.0.into_raw(a)
    }
    fn modulus(&self) -> &T {
        self.0.modulus()
    }
}

impl<T> FieldFor for T
where
    T: const_num_traits::HasPersonality
        + Copy
        + PartialEq
        + PartialOrd
        + crate::parity::Parity
        + const_num_traits::ops::overflowing::OverflowingAdd<Output = T>
        + const_num_traits::BitsPrecision
        + const_num_traits::One
        + const_num_traits::Zero
        + const_num_traits::WithPrecision
        + const_num_traits::WrappingAdd<Output = T>
        + const_num_traits::WrappingMul<Output = T>
        + const_num_traits::WrappingSub<Output = T>
        // `Field::new` (below) is bounded on `MontStorage`, which is `zeroize`-gated
        // to require `Zeroize`. Without this the blanket is vacuous with `zeroize`
        // off but unsatisfiable with it on — every real consumer sets `zeroize`.
        + MontStorage,
    FieldView<T, <T as const_num_traits::HasPersonality>::P>: FieldOps<Backend = T>,
{
    type Field = FieldView<T, <T as const_num_traits::HasPersonality>::P>;
    fn field(modulus: T) -> Option<Self::Field> {
        Field::<T, <T as const_num_traits::HasPersonality>::P>::new(modulus).map(FieldView)
    }
}

// The Montgomery `Field` is one reduction strategy; `SchoolbookField` is the
// other, exposed through the *same* `FieldOps` surface so verify code is
// strategy-agnostic. Its residue carries ring-width by construction: `reduce`,
// `zero`, `one` seed at the modulus width, and the pre-reduced `_pr` ops
// preserve it. Schoolbook is variable-time (the `>= m` branch), so it is
// Nct-only — the Ct strategy is always Montgomery.

/// A plain (non-Montgomery) residue in `[0, m)`, carried at the ring width.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SchoolbookResidue<'f, T> {
    val: T,
    _brand: core::marker::PhantomData<&'f ()>,
}

/// Schoolbook (double-and-add / peasant) modular arithmetic as a `FieldOps`
/// strategy. `Copy` carriers only (the `basic` flavor); the modulus is stored
/// at its own (ring) width.
#[derive(Clone, Debug)]
pub struct SchoolbookField<T> {
    modulus: T,
}

impl<T> SchoolbookField<T> {
    /// Build a schoolbook field over `modulus`. Rejects `modulus < 2`.
    pub fn new(modulus: T) -> Option<Self>
    where
        T: const_num_traits::One + PartialOrd,
    {
        (modulus > T::one()).then_some(SchoolbookField { modulus })
    }

    fn wrap<'f>(&self, val: T) -> SchoolbookResidue<'f, T> {
        SchoolbookResidue {
            val,
            _brand: core::marker::PhantomData,
        }
    }
}

impl<T> FieldOps for SchoolbookField<T>
where
    T: Copy
        + const_num_traits::Zero
        + const_num_traits::One
        + PartialEq
        + PartialOrd
        + crate::parity::Parity
        + crate::NonCt
        + const_num_traits::WithPrecision
        + const_num_traits::WrappingAdd<Output = T>
        + const_num_traits::WrappingSub<Output = T>
        + const_num_traits::ops::overflowing::OverflowingAdd<Output = T>
        + const_num_traits::ops::overflowing::OverflowingMul<Output = T>
        + core::ops::Rem<Output = T>
        + core::ops::Div<Output = T>
        + core::ops::Sub<Output = T>
        + core::ops::Shr<usize, Output = T>
        + core::ops::ShrAssign<usize>,
{
    type Backend = T;
    type Residue<'f>
        = SchoolbookResidue<'f, T>
    where
        Self: 'f;

    fn reduce<'f>(&'f self, raw: &T) -> SchoolbookResidue<'f, T> {
        // Enter the ring: reduce, then widen to ring width.
        self.wrap((*raw % self.modulus).widen_to_precision_of(&self.modulus))
    }
    fn mul<'f>(
        &'f self,
        a: &SchoolbookResidue<'f, T>,
        b: &SchoolbookResidue<'f, T>,
    ) -> SchoolbookResidue<'f, T> {
        self.wrap(crate::mul::basic_mod_mul_pr(a.val, b.val, self.modulus))
    }
    fn add<'f>(
        &'f self,
        a: &SchoolbookResidue<'f, T>,
        b: &SchoolbookResidue<'f, T>,
    ) -> SchoolbookResidue<'f, T> {
        self.wrap(crate::add::basic_mod_add_pr(a.val, b.val, self.modulus))
    }
    fn sub<'f>(
        &'f self,
        a: &SchoolbookResidue<'f, T>,
        b: &SchoolbookResidue<'f, T>,
    ) -> SchoolbookResidue<'f, T> {
        self.wrap(crate::sub::basic_mod_sub_pr(a.val, b.val, self.modulus))
    }
    fn exp<'f>(&'f self, base: &SchoolbookResidue<'f, T>, e: &T) -> SchoolbookResidue<'f, T> {
        // Re-establish ring width: `basic_mod_exp_pr` returns a minimal-width
        // `T::one()` for exponent 0 (loop skipped), which would be a narrow
        // residue on a runtime-width carrier.
        self.wrap(
            crate::exp::basic_mod_exp_pr(base.val, *e, self.modulus)
                .widen_to_precision_of(&self.modulus),
        )
    }
    fn inv<'f>(&'f self, a: &SchoolbookResidue<'f, T>) -> Option<SchoolbookResidue<'f, T>> {
        // Extended Euclid, not Fermat — the strategy-neutral `inv` names the op.
        crate::inv::basic_mod_inv(a.val, self.modulus)
            .map(|v| self.wrap(v.widen_to_precision_of(&self.modulus)))
    }
    fn one(&self) -> SchoolbookResidue<'_, T> {
        self.wrap(T::one_with_precision_of(&self.modulus))
    }
    fn zero(&self) -> SchoolbookResidue<'_, T> {
        self.wrap(T::zero_with_precision_of(&self.modulus))
    }
    fn into_raw(&self, a: &SchoolbookResidue<'_, T>) -> T {
        a.val
    }
    fn modulus(&self) -> &T {
        &self.modulus
    }
}

/// Schoolbook modular arithmetic as a `FieldOps` strategy for **non-`Copy`**
/// carriers — the heap/`Clone` verify path. Delegates to the `constrained_*`
/// reference-based free functions (the same arithmetic the `Copy`
/// [`SchoolbookField`] runs by value), so a `Clone` heap carrier drives verify
/// without the `Copy`/Montgomery/CIOS surface. Nct/variable-time only (no
/// `subtle`), so it cannot resolve for a constant-time path.
#[derive(Clone, Debug)]
pub struct SchoolbookFieldRef<T> {
    modulus: T,
}

impl<T> SchoolbookFieldRef<T> {
    /// Build a schoolbook field over `modulus`. Rejects `modulus < 2`.
    pub fn new(modulus: T) -> Option<Self>
    where
        T: const_num_traits::One + PartialOrd,
    {
        (modulus > T::one()).then_some(SchoolbookFieldRef { modulus })
    }

    fn wrap<'f>(&self, val: T) -> SchoolbookResidue<'f, T> {
        SchoolbookResidue {
            val,
            _brand: core::marker::PhantomData,
        }
    }
}

impl<T> FieldOps for SchoolbookFieldRef<T>
where
    T: Clone
        + const_num_traits::Zero
        + const_num_traits::One
        + PartialOrd
        + crate::NonCt
        + const_num_traits::WithPrecision
        + const_num_traits::WrappingAdd<Output = T>
        + const_num_traits::WrappingSub<Output = T>
        + const_num_traits::ops::overflowing::OverflowingAdd<Output = T>
        + const_num_traits::ops::overflowing::OverflowingMul<Output = T>
        + core::ops::Sub<Output = T>
        + core::ops::Shr<usize, Output = T>
        + core::ops::ShrAssign<usize>,
    for<'a> T: core::ops::RemAssign<&'a T>
        + core::ops::Add<&'a T, Output = T>
        + core::ops::Sub<&'a T, Output = T>,
    for<'a> &'a T: core::ops::Rem<&'a T, Output = T>
        + core::ops::Sub<T, Output = T>
        + core::ops::Div<&'a T, Output = T>
        + crate::parity::Parity,
{
    type Backend = T;
    type Residue<'f>
        = SchoolbookResidue<'f, T>
    where
        Self: 'f;

    fn reduce<'f>(&'f self, raw: &T) -> SchoolbookResidue<'f, T> {
        // Enter the ring: reduce (by-ref), then widen to ring width.
        self.wrap((raw % &self.modulus).widen_to_precision_of(&self.modulus))
    }
    fn mul<'f>(
        &'f self,
        a: &SchoolbookResidue<'f, T>,
        b: &SchoolbookResidue<'f, T>,
    ) -> SchoolbookResidue<'f, T> {
        self.wrap(crate::mul::constrained_mod_mul(
            a.val.clone(),
            &b.val,
            &self.modulus,
        ))
    }
    fn add<'f>(
        &'f self,
        a: &SchoolbookResidue<'f, T>,
        b: &SchoolbookResidue<'f, T>,
    ) -> SchoolbookResidue<'f, T> {
        self.wrap(crate::add::constrained_mod_add(
            a.val.clone(),
            &b.val,
            &self.modulus,
        ))
    }
    fn sub<'f>(
        &'f self,
        a: &SchoolbookResidue<'f, T>,
        b: &SchoolbookResidue<'f, T>,
    ) -> SchoolbookResidue<'f, T> {
        self.wrap(crate::sub::constrained_mod_sub(
            a.val.clone(),
            &b.val,
            &self.modulus,
        ))
    }
    fn exp<'f>(&'f self, base: &SchoolbookResidue<'f, T>, e: &T) -> SchoolbookResidue<'f, T> {
        // Re-establish ring width (as `SchoolbookField::exp`): exponent 0 skips
        // the loop and yields a minimal-width `one`.
        self.wrap(
            crate::exp::constrained_mod_exp(base.val.clone(), e, &self.modulus)
                .widen_to_precision_of(&self.modulus),
        )
    }
    fn inv<'f>(&'f self, a: &SchoolbookResidue<'f, T>) -> Option<SchoolbookResidue<'f, T>> {
        // Extended Euclid (strategy-neutral `inv`), not Fermat.
        crate::inv::constrained_mod_inv(a.val.clone(), &self.modulus)
            .map(|v| self.wrap(v.widen_to_precision_of(&self.modulus)))
    }
    fn one(&self) -> SchoolbookResidue<'_, T> {
        self.wrap(T::one_with_precision_of(&self.modulus))
    }
    fn zero(&self) -> SchoolbookResidue<'_, T> {
        self.wrap(T::zero_with_precision_of(&self.modulus))
    }
    fn into_raw(&self, a: &SchoolbookResidue<'_, T>) -> T {
        a.val.clone()
    }
    fn modulus(&self) -> &T {
        &self.modulus
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use fixed_bigint::FixedUInt;
    use subtle::Choice;
    #[cfg(feature = "zeroize")]
    use zeroize::Zeroize;

    // Field<T, P> requires the right combination of T-bounds for the chosen
    // P (CiosMontMul for Nct, CiosMontMulCt for Ct), which in practice means
    // T must be a FixedUInt of the matching personality. Small tests use
    // FixedUInt<u8, 2> aliases for tight ranges; larger tests use the U128
    // family. Cross-personality tests bridge values via `.into()` (Nct → Ct)
    // and `.forget_ct()` (explicit Ct → Nct).
    type U16 = FixedUInt<u8, 2>;
    type U16Ct = FixedUInt<u8, 2, Ct>;
    type U128Ct = FixedUInt<u32, 4, Ct>;

    fn u16(n: u16) -> U16 {
        U16::from(n)
    }

    fn u16ct(n: u16) -> U16Ct {
        U16Ct::from(n)
    }

    // Nct `Field`/`Residue` API matrix: reduce/into_raw round-trip, add/sub/mul,
    // exp, and Fermat inverse (prime modulus), cross-checked against a u64
    // oracle, across every backend.
    macro_rules! field_test_module {
        ($stem:ident, $type_path:path, $(type $td:ty = $te:ty;)?) => {
            paste::paste! {
                mod [<$stem _field_tests>] {
                    #[allow(unused_imports)]
                    use $type_path;
                    $( type $td = $te; )?
                    use crate::Field;

                    const M: u64 = 251; // prime, fits u8

                    fn field() -> Field<U256> {
                        Field::new(U256::from(251u8)).unwrap()
                    }

                    #[test]
                    fn reduce_roundtrip() {
                        let f = field();
                        for raw in [0u8, 1, 2, 100, 250] {
                            assert_eq!(
                                f.into_raw(&f.reduce(&U256::from(raw))),
                                U256::from(raw),
                                "roundtrip {raw}"
                            );
                        }
                    }

                    #[test]
                    fn add_sub_mul() {
                        let f = field();
                        for a in [3u8, 100, 250] {
                            for b in [7u8, 200, 249] {
                                let ra = f.reduce(&U256::from(a));
                                let rb = f.reduce(&U256::from(b));
                                let add = ((a as u64 + b as u64) % M) as u8;
                                let sub = ((a as u64 + M - b as u64) % M) as u8;
                                let mul = ((a as u64 * b as u64) % M) as u8;
                                assert_eq!(f.into_raw(&f.add(&ra, &rb)), U256::from(add), "add {a}+{b}");
                                assert_eq!(f.into_raw(&f.sub(&ra, &rb)), U256::from(sub), "sub {a}-{b}");
                                assert_eq!(f.into_raw(&f.mul(&ra, &rb)), U256::from(mul), "mul {a}*{b}");
                            }
                        }
                    }

                    #[test]
                    fn exp_matches_oracle() {
                        let f = field();
                        for base in [2u8, 7, 200] {
                            for e in [0u8, 1, 5, 17] {
                                let want = crate::exp::basic_mod_exp(base as u64, e as u64, M) as u8;
                                let got = f.into_raw(&f.exp(&f.reduce(&U256::from(base)), &U256::from(e)));
                                assert_eq!(got, U256::from(want), "exp {base}^{e}");
                            }
                        }
                    }

                    #[test]
                    fn inv_fermat_roundtrip() {
                        let f = field();
                        for a in [1u8, 2, 100, 250] {
                            let ra = f.reduce(&U256::from(a));
                            let inv = f.inv_fermat(&ra).expect("prime modulus invertible");
                            assert_eq!(f.into_raw(&f.mul(&ra, &inv)), U256::from(1u8), "inv {a}");
                        }
                    }
                }
            }
        };
    }

    field_test_module!(
        fixed_bigint,
        fixed_bigint::FixedUInt,
        type U256 = fixed_bigint::FixedUInt<u8, 4>;
    );

    field_test_module!(
        heapless_bigint,
        fixed_bigint::HeaplessBigInt,
        type U256 = fixed_bigint::HeaplessBigInt<u8, 4>;
    );

    // bnum / crypto-bigint expose a ready `U256`; the type-path import *is* the
    // alias, so no `type U256 =`.
    field_test_module!(bnum_patched, bnum_patched::types::U256,);

    field_test_module!(crypto_bigint_patched, crypto_bigint_patched::U256,);

    // num-bigint (`FixedWidthBigUint`) is intentionally absent: the Montgomery
    // `Field`/CIOS path is `Copy`-bound (row ops copy limbs), and it is a
    // heap-allocated non-`Copy` carrier. It rides the `SchoolbookFieldRef` matrix
    // below instead.

    // SchoolbookFieldRef matrix: the non-`Copy` verify field. Same
    // reduce/add/sub/mul/exp/inv surface as the Montgomery matrix, checked
    // against a u64 oracle — but over `Clone` (incl. heap) carriers, so the
    // num-bigint `FixedWidthBigUint` heap carrier the Montgomery matrix excludes
    // runs here.
    macro_rules! schoolbook_ref_test_module {
        ($stem:ident, $type_path:path, $(type $td:ty = $te:ty;)?) => {
            paste::paste! {
                mod [<$stem _schoolbook_ref_tests>] {
                    #[allow(unused_imports)]
                    use $type_path;
                    $( type $td = $te; )?
                    use crate::{FieldOps, SchoolbookFieldRef};

                    const M: u64 = 251; // prime, fits u8

                    fn field() -> SchoolbookFieldRef<U256> {
                        SchoolbookFieldRef::new(U256::from(251u8)).unwrap()
                    }

                    #[test]
                    fn reduce_roundtrip() {
                        let f = field();
                        for raw in [0u8, 1, 2, 100, 250] {
                            assert_eq!(
                                f.into_raw(&f.reduce(&U256::from(raw))),
                                U256::from(raw),
                                "roundtrip {raw}"
                            );
                        }
                    }

                    #[test]
                    fn add_sub_mul() {
                        let f = field();
                        for a in [3u8, 100, 250] {
                            for b in [7u8, 200, 249] {
                                let ra = f.reduce(&U256::from(a));
                                let rb = f.reduce(&U256::from(b));
                                let add = ((a as u64 + b as u64) % M) as u8;
                                let sub = ((a as u64 + M - b as u64) % M) as u8;
                                let mul = ((a as u64 * b as u64) % M) as u8;
                                assert_eq!(f.into_raw(&f.add(&ra, &rb)), U256::from(add), "add {a}+{b}");
                                assert_eq!(f.into_raw(&f.sub(&ra, &rb)), U256::from(sub), "sub {a}-{b}");
                                assert_eq!(f.into_raw(&f.mul(&ra, &rb)), U256::from(mul), "mul {a}*{b}");
                            }
                        }
                    }

                    #[test]
                    fn exp_matches_oracle() {
                        let f = field();
                        for base in [2u8, 7, 200] {
                            for e in [0u8, 1, 5, 17] {
                                let want = crate::exp::basic_mod_exp(base as u64, e as u64, M) as u8;
                                let got = f.into_raw(&f.exp(&f.reduce(&U256::from(base)), &U256::from(e)));
                                assert_eq!(got, U256::from(want), "exp {base}^{e}");
                            }
                        }
                    }

                    #[test]
                    fn inv_roundtrip_and_zero() {
                        let f = field();
                        // Prime modulus: every nonzero residue is invertible.
                        for a in [1u8, 2, 100, 250] {
                            let ra = f.reduce(&U256::from(a));
                            let inv = f.inv(&ra).expect("nonzero invertible mod prime");
                            assert_eq!(f.into_raw(&f.mul(&ra, &inv)), U256::from(1u8), "inv {a}");
                        }
                        assert!(f.inv(&f.zero()).is_none(), "inv(0) is None");
                    }
                }
            }
        };
    }

    schoolbook_ref_test_module!(
        fixed_bigint,
        fixed_bigint::FixedUInt,
        type U256 = fixed_bigint::FixedUInt<u8, 4>;
    );
    schoolbook_ref_test_module!(
        heapless_bigint,
        fixed_bigint::HeaplessBigInt,
        type U256 = fixed_bigint::HeaplessBigInt<u8, 4>;
    );
    schoolbook_ref_test_module!(bnum_patched, bnum_patched::types::U256,);
    schoolbook_ref_test_module!(crypto_bigint_patched, crypto_bigint_patched::U256,);
    // Keystone row: the heap/`Clone` num-bigint carrier driving every FieldOps op.
    schoolbook_ref_test_module!(
        num_bigint_patched,
        num_bigint_patched::FixedWidthBigUint,
        type U256 = num_bigint_patched::FixedWidthBigUint;
    );

    // Ct `FieldCt` matrix: the constant-time surface (reduce/mul + the
    // Bernstein-Yang `inv_safegcd_ct` RSA-blinding path), across Ct-personality
    // carriers.
    macro_rules! field_ct_test_module {
        ($stem:ident, $type_path:path, $(type $td:ty = $te:ty;)?) => {
            paste::paste! {
                mod [<$stem _field_ct_tests>] {
                    #[allow(unused_imports)]
                    use $type_path;
                    $( type $td = $te; )?
                    use crate::FieldCt;

                    const M: u64 = 251; // prime, fits u8

                    #[test]
                    fn ct_reduce_mul() {
                        let f = FieldCt::<U256>::new(U256::from(251u8)).unwrap();
                        for raw in [0u8, 1, 100, 250] {
                            assert_eq!(f.into_raw(&f.reduce(&U256::from(raw))), U256::from(raw));
                        }
                        for (a, b) in [(7u8, 5u8), (200, 199), (250, 2)] {
                            let ra = f.reduce(&U256::from(a));
                            let rb = f.reduce(&U256::from(b));
                            let mul = ((a as u64 * b as u64) % M) as u8;
                            assert_eq!(f.into_raw(&f.mul(&ra, &rb)), U256::from(mul), "mul {a}*{b}");
                        }
                    }

                    #[test]
                    fn ct_inv_safegcd_roundtrip() {
                        let f = FieldCt::<U256>::new(U256::from(251u8)).unwrap();
                        for a in [1u8, 2, 100, 250] {
                            let ra = f.reduce(&U256::from(a));
                            let inv = f.inv_safegcd_ct(&ra);
                            assert_eq!(inv.is_some().unwrap_u8(), 1, "inv exists {a}");
                            assert_eq!(
                                f.into_raw(&f.mul(&ra, &inv.unwrap())),
                                U256::from(1u8),
                                "v*inv==1 for {a}"
                            );
                        }
                    }
                }
            }
        };
    }

    field_ct_test_module!(
        fixed_bigint,
        fixed_bigint::FixedUInt,
        type U256 = fixed_bigint::FixedUInt<u8, 4, const_num_traits::Ct>;
    );

    field_ct_test_module!(
        heapless_bigint,
        fixed_bigint::HeaplessBigInt,
        type U256 = fixed_bigint::HeaplessBigInt<u8, 4, const_num_traits::Ct>;
    );

    #[test]
    fn round_trip_small() {
        let f: Field<U16> = Field::new(u16(13)).unwrap();
        for raw in 0u16..13 {
            let r = f.reduce(&u16(raw));
            assert_eq!(f.into_raw(&r), u16(raw), "round trip failed for {raw}");
        }
    }

    #[test]
    fn new_odd_matches_new() {
        // The infallible Odd-typestate constructor and the runtime-checked
        // `Option`-returning one must agree on the precompute (modulus,
        // n_prime, r_mod_n, r2_mod_n) for the same modulus value.
        let m = u16(13);
        let modulus_odd = Odd::new(m).expect("13 is odd");
        let from_odd: Field<U16> = Field::new_odd(modulus_odd);
        let from_opt: Field<U16> = Field::new(m).unwrap();
        assert_eq!(from_odd.modulus(), from_opt.modulus());
        // Round-trip through Field::mul under each to confirm the precompute
        // tables match observably.
        let a = from_odd.reduce(&u16(7));
        let b = from_odd.reduce(&u16(5));
        let via_odd = from_odd.into_raw(&from_odd.mul(&a, &b));
        let a2 = from_opt.reduce(&u16(7));
        let b2 = from_opt.reduce(&u16(5));
        let via_opt = from_opt.into_raw(&from_opt.mul(&a2, &b2));
        assert_eq!(via_odd, via_opt);
        assert_eq!(via_odd, u16(35 % 13));
    }

    #[test]
    fn new_rejects_even_and_zero() {
        // Wrapper preserves the rejection semantics of the old API.
        assert!(Field::<U16>::new(u16(0)).is_none());
        assert!(Field::<U16>::new(u16(12)).is_none()); // even
        assert!(Field::<U16>::new(u16(13)).is_some()); // odd
    }

    #[cfg(feature = "zeroize")]
    #[test]
    fn field_zeroize_clears_modulus_and_constants() {
        let mut field = Field::<U16Ct, Ct>::new(u16ct(13)).unwrap();
        zeroize::Zeroize::zeroize(&mut field);
        let zero = u16ct(0);
        assert!(field.modulus == zero && field.n_prime == zero);
        assert!(field.r_mod_n == zero && field.r2_mod_n == zero);
    }

    /// `try_new_odd_ct` produces a `CtOption<Field<T, Ct>>` whose
    /// `Some`-ness tracks `T::ct_is_odd`. The precompute runs
    /// unconditionally; the parity check is masked, not branched. Test
    /// on `u32` (which impls `CtParity` directly) since that's the
    /// straightforward case — the RSA-CRT consumer pattern will be on a
    /// bigint type, but the contract we're pinning here is the
    /// modmath-side adapter.
    #[test]
    fn try_new_odd_ct_masks_parity() {
        // Even modulus → `None`-masked.
        let even = Field::<u32, Ct>::try_new_odd_ct(12);
        assert_eq!(even.is_some().unwrap_u8(), 0);

        // Zero is even → `None`-masked.
        let zero = Field::<u32, Ct>::try_new_odd_ct(0);
        assert_eq!(zero.is_some().unwrap_u8(), 0);

        // Odd modulus → `Some` with a usable Field.
        let odd = Field::<u32, Ct>::try_new_odd_ct(13);
        assert_eq!(odd.is_some().unwrap_u8(), 1);
        let field: Field<u32, Ct> = odd.unwrap();
        // Same precompute as the infallible boundary constructor:
        let baseline = Field::<u32, Ct>::new_odd(Odd::new(13u32).unwrap());
        assert_eq!(field.modulus(), baseline.modulus());
    }

    /// `Field::new_odd_ct` (the CT precompute path) must produce
    /// identical precompute values to `Field::new_odd` (the
    /// variable-time path) for every modulus. Pins the contract that
    /// `mod_double_ct` / `mod_exp2_ct` are CT-equivalent, not just
    /// "CT but different output."
    #[test]
    fn new_odd_ct_precompute_matches_new_odd() {
        for m in [3u32, 5, 7, 11, 13, 97, 65521, 0x7FFF_FFE7] {
            let modulus = Odd::new(m).unwrap();
            let f_nct = Field::<u32, Ct>::new_odd(modulus);
            let f_ct = Field::<u32, Ct>::new_odd_ct(modulus);
            assert_eq!(f_nct.modulus(), f_ct.modulus(), "modulus mismatch at m={m}");
            assert_eq!(f_nct.n_prime, f_ct.n_prime, "n_prime mismatch at m={m}");
            assert_eq!(f_nct.r_mod_n, f_ct.r_mod_n, "r_mod_n mismatch at m={m}");
            assert_eq!(f_nct.r2_mod_n, f_ct.r2_mod_n, "r2_mod_n mismatch at m={m}");
        }
    }

    /// CT precompute on multi-limb FixedUInt produces identical
    /// output to the variable-time precompute. The actual RSA-CRT
    /// shape — the precompute is what would silently produce
    /// wrong results if `mod_double_ct` had a bug.
    #[test]
    fn new_odd_ct_precompute_matches_new_odd_fixed_bigint() {
        // 128-bit odd modulus (composite, RSA-CRT-shape)
        let m = U128Ct::from(0xFFFF_FFFF_FFFF_FFE7u64);
        let modulus = Odd::new(m).unwrap();
        let f_nct = Field::<U128Ct, Ct>::new_odd(modulus);
        let f_ct = Field::<U128Ct, Ct>::new_odd_ct(modulus);
        assert_eq!(f_nct.modulus(), f_ct.modulus());
        assert_eq!(f_nct.n_prime, f_ct.n_prime);
        assert_eq!(f_nct.r_mod_n, f_ct.r_mod_n);
        assert_eq!(f_nct.r2_mod_n, f_ct.r2_mod_n);
    }

    #[test]
    fn ct_add_mont_all_byte_residues() {
        for m in (1u8..=u8::MAX).step_by(2) {
            let f = Field::<u8, Ct>::new(m).unwrap();
            for a in 0..m {
                for b in 0..m {
                    let expected = (u16::from(a) + u16::from(b)) % u16::from(m);
                    assert_eq!(f.add_mont(&a, &b), expected as u8, "{a} + {b} mod {m}");
                }
            }
        }
    }

    #[test]
    fn ct_add_full_width_modulus() {
        // R = 2^16 is 1 modulo 65535, so the Montgomery values equal the inputs.
        let f = FieldCt::new(u16ct(u16::MAX)).unwrap();
        for (a, b, expected) in [
            (255, 1, 256),
            (65534, 1, 0),
            (65534, 2, 1),
            (65534, 65534, 65533),
        ] {
            let a = f.reduce(&u16ct(a));
            let b = f.reduce(&u16ct(b));
            let mut out = f.zero();
            f.add_into(&mut out, &a, &b);
            assert_eq!(f.into_raw(&out), u16ct(expected));
            assert_eq!(f.into_raw(&f.add(&a, &b)), u16ct(expected));
        }
    }

    #[test]
    fn add_sub_mul_small() {
        let f: Field<U16> = Field::new(u16(13)).unwrap();
        for a_raw in 0u16..13 {
            for b_raw in 0u16..13 {
                let a = f.reduce(&u16(a_raw));
                let b = f.reduce(&u16(b_raw));
                assert_eq!(f.into_raw(&f.add(&a, &b)), u16((a_raw + b_raw) % 13));
                assert_eq!(
                    f.into_raw(&f.sub(&a, &b)),
                    u16((a_raw + 13 - b_raw) % 13),
                    "sub failed for {a_raw}, {b_raw}"
                );
                assert_eq!(f.into_raw(&f.mul(&a, &b)), u16((a_raw * b_raw) % 13));
            }
        }
    }

    #[test]
    fn zero_one_identity_small() {
        let f: Field<U16> = Field::new(u16(13)).unwrap();
        let z = f.zero();
        let o = f.one();
        assert_eq!(f.into_raw(&z), u16(0));
        assert_eq!(f.into_raw(&o), u16(1));
        // a + 0 = a, a * 1 = a
        for raw in 0u16..13 {
            let a = f.reduce(&u16(raw));
            assert_eq!(f.into_raw(&f.add(&a, &z)), u16(raw));
            assert_eq!(f.into_raw(&f.mul(&a, &o)), u16(raw));
        }
    }

    #[test]
    fn exp_small() {
        let f: Field<U16> = Field::new(u16(13)).unwrap();
        // 7^5 mod 13 = 11
        let base = f.reduce(&u16(7));
        let result = f.exp(&base, &u16(5));
        assert_eq!(f.into_raw(&result), u16(11));
        // x^0 = 1
        let r0 = f.exp(&base, &u16(0));
        assert_eq!(f.into_raw(&r0), u16(1));
    }

    #[test]
    fn ct_round_trip_small() {
        let f = FieldCt::new(u16ct(13)).unwrap();
        for raw in 0u16..13 {
            let r = f.reduce(&u16ct(raw));
            assert_eq!(f.into_raw(&r), u16ct(raw));
        }
    }

    #[test]
    fn ct_matches_nct_small() {
        let f: Field<U16> = Field::new(u16(13)).unwrap();
        let fc = FieldCt::new(u16ct(13)).unwrap();
        for a_raw in 0u16..13 {
            for b_raw in 0u16..13 {
                let a = f.reduce(&u16(a_raw));
                let b = f.reduce(&u16(b_raw));
                let ac = fc.reduce(&u16ct(a_raw));
                let bc = fc.reduce(&u16ct(b_raw));

                assert_eq!(
                    f.into_raw(&f.add(&a, &b)),
                    fc.into_raw(&fc.add(&ac, &bc)).forget_ct()
                );
                assert_eq!(
                    f.into_raw(&f.sub(&a, &b)),
                    fc.into_raw(&fc.sub(&ac, &bc)).forget_ct()
                );
                assert_eq!(
                    f.into_raw(&f.mul(&a, &b)),
                    fc.into_raw(&fc.mul(&ac, &bc)).forget_ct()
                );
            }
        }
        // exp cross-check
        let base = f.reduce(&u16(7));
        let base_ct = fc.reduce(&u16ct(7));
        for e in 0u16..20 {
            assert_eq!(
                f.into_raw(&f.exp(&base, &u16(e))),
                fc.into_raw(&fc.exp(&base_ct, &u16ct(e))).forget_ct()
            );
        }
    }

    /// The `_into` ops match their by-value siblings, and a buffer one op
    /// wrote works as an input to the next.
    #[test]
    fn in_place_matches_by_value_small() {
        let f: Field<U16> = Field::new(u16(13)).unwrap();
        let fc = FieldCt::new(u16ct(13)).unwrap();
        let mut nct_buf = f.reduce(&u16(0));
        let mut ct_buf = fc.reduce(&u16ct(0));
        for a_raw in 0u16..13 {
            for b_raw in 0u16..13 {
                let a = f.reduce(&u16(a_raw));
                let b = f.reduce(&u16(b_raw));
                let ac = fc.reduce(&u16ct(a_raw));
                let bc = fc.reduce(&u16ct(b_raw));

                f.add_into(&mut nct_buf, &a, &b);
                assert_eq!(f.into_raw(&nct_buf), f.into_raw(&f.add(&a, &b)));
                f.sub_into(&mut nct_buf, &a, &b);
                assert_eq!(f.into_raw(&nct_buf), f.into_raw(&f.sub(&a, &b)));
                f.mul_into(&mut nct_buf, &a, &b);
                assert_eq!(f.into_raw(&nct_buf), f.into_raw(&f.mul(&a, &b)));

                fc.add_into(&mut ct_buf, &ac, &bc);
                assert_eq!(
                    fc.into_raw(&ct_buf).forget_ct(),
                    fc.into_raw(&fc.add(&ac, &bc)).forget_ct()
                );
                fc.sub_into(&mut ct_buf, &ac, &bc);
                assert_eq!(
                    fc.into_raw(&ct_buf).forget_ct(),
                    fc.into_raw(&fc.sub(&ac, &bc)).forget_ct()
                );
                fc.mul_into(&mut ct_buf, &ac, &bc);
                assert_eq!(
                    fc.into_raw(&ct_buf).forget_ct(),
                    fc.into_raw(&fc.mul(&ac, &bc)).forget_ct()
                );
            }
        }
        // 7*5 = 9, 9 + 7 = 3 (mod 13).
        let a = f.reduce(&u16(7));
        let b = f.reduce(&u16(5));
        let mut t = f.reduce(&u16(0));
        let mut u = f.reduce(&u16(0));
        f.mul_into(&mut t, &a, &b);
        f.add_into(&mut u, &t, &a);
        assert_eq!(f.into_raw(&u), u16(3));
    }

    #[test]
    fn ct_cswap_small() {
        let f = FieldCt::new(u16ct(13)).unwrap();
        let mut a = f.reduce(&u16ct(3));
        let mut b = f.reduce(&u16ct(7));
        // choice = 0: no swap
        ResidueCt::cswap(Choice::from(0), &mut a, &mut b);
        assert_eq!(f.into_raw(&a), u16ct(3));
        assert_eq!(f.into_raw(&b), u16ct(7));
        // choice = 1: swap
        ResidueCt::cswap(Choice::from(1), &mut a, &mut b);
        assert_eq!(f.into_raw(&a), u16ct(7));
        assert_eq!(f.into_raw(&b), u16ct(3));
    }

    /// Under personality, the safe NCT → CT bridge requires converting the
    /// underlying T's personality (free `.into()` from fixed-bigint), then
    /// constructing a fresh `Field<_, Ct>` on the Ct-typed modulus. Same-T
    /// `Field<T, Nct> -> Field<T, Ct>` conversion is degenerate (the per-P
    /// impl blocks have disjoint trait bounds, so the result is a methodless
    /// variant); this test documents the actual bridge pattern.
    #[test]
    fn nct_to_ct_upgrade_small() {
        let f: Field<U16> = Field::new(u16(13)).unwrap();
        let modulus_ct: U16Ct = (*f.modulus()).into();
        let fc = FieldCt::new(modulus_ct).unwrap();
        let a = fc.reduce(&u16ct(7));
        let b = fc.reduce(&u16ct(5));
        assert_eq!(fc.into_raw(&fc.mul(&a, &b)), u16ct(9)); // 35 mod 13 = 9
    }

    #[test]
    fn ct_exp_handles_different_exponent_and_modulus_widths() {
        use fixed_bigint::HeaplessBigInt;
        type H = HeaplessBigInt<u8, 4, Ct>;

        // The exponent's high limb must contribute even for a one-limb modulus.
        let f = FieldCt::<H>::new(H::from(13u8)).unwrap();
        let base = f.reduce(&H::from(2u8));
        assert_eq!(f.into_raw(&f.exp(&base, &H::from(257u16))), H::from(6u8));

        // A narrow exponent is implicitly zero-extended to the modulus width.
        let f = FieldCt::<H>::new(H::from(257u16)).unwrap();
        let base = f.reduce(&H::from(2u8));
        assert_eq!(f.into_raw(&f.exp(&base, &H::from(5u8))), H::from(32u8));
        assert_eq!(f.into_raw(&f.exp(&base, &H::from(0u8))), H::from(1u8));
    }

    #[test]
    fn exp_public_exp_matches_ct_exp_small() {
        // For every (base, exp) pair, exp_public_exp must produce the same
        // result as the fixed-iteration ladder exp.
        let f = FieldCt::new(u16ct(13)).unwrap();
        let base = f.reduce(&u16ct(7));
        for e in 0u16..32 {
            let via_ladder = f.exp(&base, &u16ct(e));
            let via_pub = f.exp_public_exp(&base, &u16ct(e));
            assert_eq!(
                f.into_raw(&via_ladder),
                f.into_raw(&via_pub),
                "exp_public_exp mismatch at e={e}"
            );
        }
    }

    #[test]
    fn exp_public_exp_matches_ct_exp_u128() {
        // Same cross-check at FixedUInt<u32, 4> sizes against a few
        // characteristic exponents: 0, 1, small, a value with both low and
        // high set bits.
        let modulus = !U128Ct::from(0u64) - U128Ct::from(58u64);
        let f = FieldCt::new(modulus).unwrap();
        let base = f.reduce(&U128Ct::from(0xDEAD_BEEF_u64));
        let exps = [
            U128Ct::from(0u64),
            U128Ct::from(1u64),
            U128Ct::from(7u64),
            U128Ct::from(65537u64), // RSA-style public exponent
            U128Ct::from(0xCAFE_BABEu64),
        ];
        for e in &exps {
            let via_ladder = f.exp(&base, e);
            let via_pub = f.exp_public_exp(&base, e);
            assert_eq!(
                f.into_raw(&via_ladder),
                f.into_raw(&via_pub),
                "exp_public_exp mismatch at e={e:?}"
            );
        }
    }

    #[test]
    fn brand_round_trip_fixed_bigint_u128() {
        // A larger odd modulus.
        let modulus = !U128Ct::from(0u64) - U128Ct::from(58u64);
        let f = FieldCt::new(modulus).unwrap();
        let raw = U128Ct::from(0xDEAD_BEEF_u64);
        let r = f.reduce(&raw);
        assert_eq!(f.into_raw(&r), raw);
    }

    /// `inv_safegcd_ct` round-trip on a prime modulus. The CT
    /// composite-modulus inverse is the load-bearing primitive for RSA
    /// blinding; here we test on a prime (smaller test surface) and
    /// verify `inv * value ≡ 1 mod modulus`.
    #[test]
    fn inv_safegcd_ct_round_trip_prime_modulus() {
        let f = FieldCt::new(u16ct(13)).unwrap();
        for raw_val in 1u16..13 {
            let r = f.reduce(&u16ct(raw_val));
            let inv = f.inv_safegcd_ct(&r);
            assert_eq!(
                inv.is_some().unwrap_u8(),
                1,
                "expected inverse for {raw_val} mod 13"
            );
            let inv_residue = inv.unwrap();
            let product = f.mul(&r, &inv_residue);
            assert_eq!(
                f.into_raw(&product),
                u16ct(1),
                "{raw_val} * inv != 1 mod 13"
            );
        }
    }

    /// `inv_safegcd_ct` on a composite modulus — the RSA blinding case.
    /// Confirms the algorithm works when the modulus is `p·q`, not
    /// prime, where Fermat inversion would fail.
    #[test]
    fn inv_safegcd_ct_composite_modulus() {
        // n = 3 * 5 = 15. Coprime values: 1, 2, 4, 7, 8, 11, 13, 14.
        let f = FieldCt::new(u16ct(15)).unwrap();
        for &raw_val in &[1u16, 2, 4, 7, 8, 11, 13, 14] {
            let r = f.reduce(&u16ct(raw_val));
            let inv = f.inv_safegcd_ct(&r);
            assert_eq!(
                inv.is_some().unwrap_u8(),
                1,
                "expected inverse for {raw_val} mod 15"
            );
            let product = f.mul(&r, &inv.unwrap());
            assert_eq!(
                f.into_raw(&product),
                u16ct(1),
                "{raw_val} * inv != 1 mod 15"
            );
        }
        // Non-coprime values: safegcd returns None.
        for &raw_val in &[3u16, 5, 6, 9, 10, 12] {
            let r = f.reduce(&u16ct(raw_val));
            let inv = f.inv_safegcd_ct(&r);
            assert_eq!(
                inv.is_some().unwrap_u8(),
                0,
                "expected None for non-coprime {raw_val} mod 15"
            );
        }
    }

    /// `inv_safegcd_ct` with a modulus that occupies the full carrier
    /// width (MSB set) — the exact-width-carrier case (a 2048-bit RSA
    /// modulus in a 2048-bit `T`), scaled down to a 16-bit carrier.
    #[test]
    fn inv_safegcd_ct_full_width_modulus() {
        // U16Ct = FixedUInt<u8, 2, Ct> — 16-bit carrier holding the
        // odd 16-bit modulus 0xFFFD = 13 · 71² (MSB set, composite).
        let modulus = u16ct(0xFFFD);
        let f = FieldCt::new(modulus).unwrap();
        for raw_val in [1u16, 2, 7, 0xBEEF, 0xFFFC] {
            let r = f.reduce(&u16ct(raw_val));
            let inv = f.inv_safegcd_ct(&r);
            assert_eq!(
                inv.is_some().unwrap_u8(),
                1,
                "expected inverse for {raw_val:#x} mod 0xFFFD"
            );
            let product = f.mul(&r, &inv.unwrap());
            assert_eq!(
                f.into_raw(&product),
                u16ct(1),
                "{raw_val:#x} * inv != 1 mod 0xFFFD"
            );
        }
        // Non-coprime (shares factor 13) still masks to None.
        let r = f.reduce(&u16ct(13));
        assert_eq!(f.inv_safegcd_ct(&r).is_some().unwrap_u8(), 0);
    }

    /// `inv_safegcd_ct` on a larger RSA-CRT-shaped composite modulus.
    /// n = p · q with small primes p, q. Confirms the algorithm runs
    /// correctly on a multi-limb FixedUInt and at sizes more
    /// representative of the RSA blinding workload than the toy
    /// `mod 15` case (still small enough that we can exhaustively
    /// check inv * value ≡ 1).
    #[test]
    fn inv_safegcd_ct_composite_modulus_u128() {
        // n = (2^32 + 7) · (2^24 + 7) — RSA-CRT-shape two-prime
        // composite, ~52 bits. safegcd handles composites; the result
        // works for any coprime value.
        let n_raw: u64 = 0x1_0000_0007 * 0x100_0007u64; // = 4503599644606465
        let modulus = U128Ct::from(n_raw);
        let f = FieldCt::new(modulus).unwrap();

        // A handful of values coprime to n. (0xDEAD_BEEF deliberately
        // omitted — it shares factor 11 with this n.)
        let test_vals = [
            U128Ct::from(1u64),
            U128Ct::from(2u64),
            U128Ct::from(3u64),
            U128Ct::from(0xCAFE_BABEu64),
            U128Ct::from(0xFEED_FACEu64),
        ];
        for v in test_vals {
            let r = f.reduce(&v);
            let inv = f.inv_safegcd_ct(&r);
            assert_eq!(
                inv.is_some().unwrap_u8(),
                1,
                "expected inverse to exist for v={:?}",
                v
            );
            let product = f.mul(&r, &inv.unwrap());
            assert_eq!(f.into_raw(&product), U128Ct::from(1u64));
        }
    }

    #[cfg(feature = "zeroize")]
    #[test]
    fn residue_zeroize_wipes_mont_small() {
        fn assert_zeroize_on_drop<T: zeroize::ZeroizeOnDrop>(_: &T) {}
        let f = FieldCt::new(u16ct(13)).unwrap();
        let mut r = f.reduce(&u16ct(7));
        assert_zeroize_on_drop(&r);
        assert_ne!(*r.mont_value(), u16ct(0));
        r.zeroize();
        assert_eq!(*r.mont_value(), u16ct(0));
    }

    #[test]
    fn residue_from_mont_escape_hatch_small() {
        // Round-trip via the escape hatch: reduce -> mont_value -> residue_from_mont.
        let f: Field<U16> = Field::new(u16(13)).unwrap();
        for raw in 0u16..13 {
            let r = f.reduce(&u16(raw));
            let mont = *r.mont_value();
            let r2 = f.residue_from_mont(mont);
            assert_eq!(f.into_raw(&r2), u16(raw));
        }
    }

    /// Documented limitation: covariance allows mixing residues across two
    /// distinct Field instances built in the same scope. Asserts current
    /// behavior (the compiler does NOT reject this) so a future generative
    /// brand can be observed as a hardening change.
    #[test]
    fn covariance_mixes_residues_documented_limitation() {
        let f1: Field<U16> = Field::new(u16(13)).unwrap();
        let f2: Field<U16> = Field::new(u16(13)).unwrap();
        let r1 = f1.reduce(&u16(5));
        // f2 accepting r1 compiles today. This is a documented limitation; a
        // generative brand would make this a type error.
        let _ = f2.into_raw(&r1);
    }

    /// Personality demonstration: the same `Field` type signature
    /// parameterized differently (`<_, Nct>` vs `<_, Ct>`) computes the
    /// same modular arithmetic, with the personality choice driving which
    /// algorithm (variable-time branch vs CT conditional-select finalize)
    /// the compiler routes to via the per-P impl blocks.
    ///
    /// Also exercises the residue type discipline: a `Residue<_, _, Nct>`
    /// passed to a `Field<_, Ct>` method would be a compile error
    /// (different `P` parameter), and vice versa. Cross-personality
    /// comparison goes through `.forget_ct()` rather than a same-type
    /// `assert_eq!`.
    #[test]
    fn field_p_personality_cross_check_small() {
        // Same modulus value, two personalities.
        let m_nct = u16(13);
        let m_ct: U16Ct = m_nct.into();

        let f_nct: Field<U16, Nct> = Field::new(m_nct).unwrap();
        let f_ct: Field<U16Ct, Ct> = Field::new(m_ct).unwrap();

        // Pick a non-trivial product and exponentiation.
        let a_nct = f_nct.reduce(&u16(7));
        let b_nct = f_nct.reduce(&u16(5));
        let a_ct = f_ct.reduce(&u16ct(7));
        let b_ct = f_ct.reduce(&u16ct(5));

        // Multiplication agrees across personalities.
        let mul_nct = f_nct.into_raw(&f_nct.mul(&a_nct, &b_nct));
        let mul_ct = f_ct.into_raw(&f_ct.mul(&a_ct, &b_ct));
        assert_eq!(mul_nct, mul_ct.forget_ct());

        // Exponentiation agrees (with different algorithms underneath:
        // f_nct.exp is variable-time square-and-multiply, f_ct.exp is
        // fixed-iteration ladder).
        let exp_nct = f_nct.into_raw(&f_nct.exp(&a_nct, &u16(11)));
        let exp_ct = f_ct.into_raw(&f_ct.exp(&a_ct, &u16ct(11)));
        assert_eq!(exp_nct, exp_ct.forget_ct());
    }

    /// The `FieldNct<T>` alias side-steps the construction-site type-
    /// ambiguity that bare `Field::new(modulus)` hits — no type annotation
    /// or turbofish required, because the alias fixes `P = Nct` at the
    /// type level (mirroring how `FieldCt::new` fixes `P = Ct`).
    ///
    /// Symmetric `ResidueNct` alias also exists for downstream consumers
    /// who want symmetric naming. Used here just for the type spelling.
    #[test]
    fn field_nct_alias_resolves_without_annotation() {
        let f = FieldNct::new(u16(13)).unwrap();
        let r: ResidueNct<'_, U16> = f.reduce(&u16(7));
        assert_eq!(f.into_raw(&r), u16(7));
        let two = f.reduce(&u16(2));
        assert_eq!(f.into_raw(&f.mul(&r, &two)), u16(14 % 13));
    }

    /// `from_precomputed` is `const fn` and usable in a const initializer.
    /// This is the constructor static-modulus consumers (PQC, embedded RSA
    /// with a baked key, etc.) reach for when they want to expose a `Field`
    /// as a `const` associated item rather than paying the runtime
    /// `Field::new` precompute.
    ///
    /// Demonstrated here over `u32` (primitive) — `Field<u32, Nct>` is
    /// methodless because `u32` doesn't impl `CiosMontMul` (MulAccOps is
    /// FixedUInt-only), but `from_precomputed` itself works for any
    /// `T: Copy`. The intended consumer path is a downstream Mont-newtype
    /// wrapper that calls modmath's standalone `wide_montgomery_mul[_ct]`
    /// free functions, using `f.modulus()` to read the static modulus.
    #[test]
    fn from_precomputed_const_construction_u32() {
        // Hand-computed Montgomery params for modulus 13 at word width 32:
        //   n_prime  = -13^-1 mod 2^32 = 0x4EC4EC4F
        //   r_mod_n  = 2^32 mod 13     = 9
        //   r2_mod_n = (2^32)^2 mod 13 = 3
        const F: Field<u32, Nct> = Field::from_precomputed(13u32, 0x4EC4EC4F, 9, 3);
        assert_eq!(*F.modulus(), 13u32);
        // The struct fields are accessible to anyone in the same crate
        // through Field::modulus(); downstream consumers driving the Mont
        // newtype pattern will pull modulus + n_prime + r/r2 via a Modulus
        // trait extension on their own side and call modmath's standalone
        // primitives. This test just proves the const-context construction
        // path is real.
    }

    /// `Field::mul_acc` + `Field::wide_redc` from a zero accumulator
    /// must equal `Field::mul` on the same operands.
    #[test]
    fn field_mul_acc_round_trip_small() {
        let f: Field<U16> = Field::new(u16(13)).unwrap();
        for a_raw in 0u16..13 {
            for b_raw in 0u16..13 {
                let a = f.reduce(&u16(a_raw));
                let b = f.reduce(&u16(b_raw));
                let direct = f.mul(&a, &b);
                let via_acc = f.wide_redc(f.mul_acc((u16(0), u16(0)), &a, &b));
                assert_eq!(f.into_raw(&direct), f.into_raw(&via_acc));
            }
        }
    }

    /// Dot product through `Field::mul_acc` + single `Field::wide_redc`
    /// must equal the direct residue-domain sum of products.
    #[test]
    fn field_mul_acc_dot_product_small() {
        let f: Field<U16> = Field::new(u16(13)).unwrap();
        let pairs: &[(u16, u16)] = &[(2, 3), (5, 7), (11, 4), (1, 12)];
        let mut acc = (u16(0), u16(0));
        for &(a_raw, b_raw) in pairs {
            let a = f.reduce(&u16(a_raw));
            let b = f.reduce(&u16(b_raw));
            acc = f.mul_acc(acc, &a, &b);
        }
        let result = f.wide_redc(acc);
        let expected: u16 = pairs
            .iter()
            .fold(0u16, |s, &(a, b)| (s + (a * b) % 13) % 13);
        assert_eq!(f.into_raw(&result), u16(expected));
    }

    /// `a * inv_fermat(a) == 1` for every nonzero residue at prime
    /// modulus 13; zero returns `None`.
    #[test]
    fn field_inv_fermat_small() {
        let f: Field<U16> = Field::new(u16(13)).unwrap();
        for raw in 1u16..13 {
            let a = f.reduce(&u16(raw));
            let inv = f.inv_fermat(&a).unwrap();
            assert_eq!(
                f.into_raw(&f.mul(&a, &inv)),
                u16(1),
                "fermat fails at {raw}"
            );
        }
        assert!(f.inv_fermat(&f.zero()).is_none());
    }

    /// Same contract as inv_fermat but via EEA path; cross-checks the
    /// two methods agree at every nonzero residue.
    #[test]
    fn field_inv_eea_small() {
        let f: Field<U16> = Field::new(u16(13)).unwrap();
        for raw in 1u16..13 {
            let a = f.reduce(&u16(raw));
            let inv_e = f.inv_eea(&a).unwrap();
            let inv_f = f.inv_fermat(&a).unwrap();
            assert_eq!(f.into_raw(&f.mul(&a, &inv_e)), u16(1), "eea fails at {raw}");
            assert_eq!(
                f.into_raw(&inv_e),
                f.into_raw(&inv_f),
                "fermat/eea disagree at {raw}"
            );
        }
        assert!(f.inv_eea(&f.zero()).is_none());
    }

    /// Ct variant of `Field::mul_acc` + `Field::wide_redc` must agree
    /// with `Field::mul`.
    #[test]
    fn field_mul_acc_ct_round_trip_small() {
        let f = FieldCt::new(u16ct(13)).unwrap();
        for a_raw in 0u16..13 {
            for b_raw in 0u16..13 {
                let a = f.reduce(&u16ct(a_raw));
                let b = f.reduce(&u16ct(b_raw));
                let direct = f.mul(&a, &b);
                let via_acc = f.wide_redc(f.mul_acc((u16ct(0), u16ct(0)), &a, &b));
                assert_eq!(f.into_raw(&direct), f.into_raw(&via_acc));
            }
        }
    }

    /// Ct `inv_fermat` must satisfy `a * inv(a) == 1` at prime modulus.
    #[test]
    fn field_inv_fermat_ct_small() {
        let f = FieldCt::new(u16ct(13)).unwrap();
        for raw in 1u16..13 {
            let a = f.reduce(&u16ct(raw));
            let inv = f.inv_fermat(&a).into_option().unwrap();
            assert_eq!(
                f.into_raw(&f.mul(&a, &inv)),
                u16ct(1),
                "ct fermat fails at {raw}"
            );
        }
        assert!(f.inv_fermat(&f.zero()).into_option().is_none());
    }

    /// `ResidueCt::ct_eq` matches `PartialEq` outcomes on representative
    /// inputs (true and false cases).
    #[test]
    fn residue_ct_eq_small() {
        let f = FieldCt::new(u16ct(13)).unwrap();
        let a = f.reduce(&u16ct(7));
        let b = f.reduce(&u16ct(7));
        let c = f.reduce(&u16ct(8));
        let eq_ab: bool = a.ct_eq(&b).into();
        let eq_ac: bool = a.ct_eq(&c).into();
        assert!(eq_ab);
        assert!(!eq_ac);
    }
    // Full Field round-trip on HeaplessBigInt at CAP == len (modulus fills the
    // carrier): the R-width precompute and the CarryingMul value-width split at
    // exact width — the full-CAP config ed25519 / 2048-bit RSA use.
    #[test]
    fn heapless_field_roundtrip() {
        use fixed_bigint::HeaplessBigInt;
        type H = HeaplessBigInt<u32, 2, const_num_traits::Nct>;
        let modulus = H::from_limbs([7u32, 1], 2); // 2^32 + 7, odd, fills CAP=2
        let w = |v: u32| H::from_limbs([v, 0], 2);
        let f: Field<H> = Field::new(modulus).unwrap();
        for raw in [3u32, 5, 200, 255, 1_000_000] {
            let r = f.reduce(&w(raw));
            assert_eq!(f.into_raw(&r), w(raw), "round trip {raw}");
        }
        let a = f.reduce(&w(3));
        let b = f.reduce(&w(5));
        assert_eq!(f.into_raw(&f.mul(&a, &b)), w(15)); // 3*5=15 < modulus
    }

    // Sub-CAP config (len < CAP): a modulus narrower than the carrier makes the
    // field width (`bits_precision` = len*word) smaller than storage, so the
    // wide-REDC precompute runs at value width on unused-capacity operands.
    // Relies on HeaplessBigInt@len behaving bit-for-bit like FixedUInt<len>;
    // guards against a future carrier change reintroducing capacity-dependent
    // arithmetic — caught here in modmath CI, not two crates downstream.
    #[test]
    fn heapless_field_roundtrip_subcap() {
        use fixed_bigint::HeaplessBigInt;
        type H = HeaplessBigInt<u8, 8, const_num_traits::Nct>; // modulus 35 -> len 1 < CAP 8
        let f: Field<H> = Field::new(H::from(35u8)).unwrap();
        // reduce/into_raw is the identity.
        for raw in [0u8, 1, 4, 17, 34] {
            assert_eq!(
                f.into_raw(&f.reduce(&H::from(raw))),
                H::from(raw),
                "round trip {raw}"
            );
        }
        // 4 * 4 = 16 mod 35.
        let a = f.reduce(&H::from(4u8));
        assert_eq!(f.into_raw(&f.mul(&a, &a)), H::from(16u8));
    }

    // CT safegcd inverse on a runtime-width carrier where the residue is
    // narrower than the modulus (small blinding factor in a wide RSA field).
    // The divstep count and shift mask must track the modulus width; a value-
    // width count silently masks valid inverses to None. Scaled-down proxy for
    // the 2048-bit RSA-blinding inverse; composite modulus, since Fermat can't
    // invert mod p·q.
    #[test]
    fn heapless_inv_safegcd_ct_narrow_value_wide_modulus() {
        use fixed_bigint::HeaplessBigInt;
        type H = HeaplessBigInt<u8, 8, Ct>; // modulus fills 2 words, operands 1
        let f = FieldCt::new(65535u16.into()).unwrap(); // 3·5·17·257
        for raw in [2u8, 4, 7, 8, 11] {
            let r = f.reduce(&H::from(raw));
            let inv = f.inv_safegcd_ct(&r);
            assert_eq!(inv.is_some().unwrap_u8(), 1, "expected inverse for {raw}");
            assert_eq!(
                f.into_raw(&f.mul(&r, &inv.unwrap())),
                H::from(1u8),
                "{raw} * inv != 1 mod 65535"
            );
        }
        for raw in [3u8, 5, 15, 17] {
            let r = f.reduce(&H::from(raw));
            assert_eq!(
                f.inv_safegcd_ct(&r).is_some().unwrap_u8(),
                0,
                "expected None for non-coprime {raw} mod 65535"
            );
        }
    }

    // Schoolbook and Montgomery agree through the same `FieldOps` surface.
    #[test]
    fn schoolbook_strategy_via_fieldops() {
        type U = FixedUInt<u8, 4>;
        let sb = SchoolbookField::new(U::from(13u8)).unwrap();
        let a = sb.reduce(&U::from(3u8));
        let b = sb.reduce(&U::from(5u8));
        assert_eq!(sb.into_raw(&sb.mul(&a, &b)), U::from(2u8)); // 15 % 13
        assert_eq!(sb.into_raw(&sb.add(&a, &b)), U::from(8u8));
        assert_eq!(sb.into_raw(&sb.sub(&b, &a)), U::from(2u8));
        assert_eq!(sb.into_raw(&sb.exp(&a, &U::from(3u8))), U::from(1u8)); // 27 % 13
        let inv = sb.inv(&a).expect("3 invertible mod 13");
        assert_eq!(sb.into_raw(&sb.mul(&a, &inv)), U::from(1u8));
        // schoolbook and Montgomery agree, both through FieldOps
        let mont = FieldView(Field::<U>::new(U::from(13u8)).unwrap());
        for x in [1u8, 2, 7, 11, 12] {
            let rs = sb.reduce(&U::from(x));
            let rm = mont.reduce(&U::from(x));
            assert_eq!(
                sb.into_raw(&sb.mul(&rs, &rs)),
                mont.into_raw(&mont.mul(&rm, &rm)),
                "sq({x})"
            );
        }
    }

    // One generic body over `FieldOps` runs on both personalities, built
    // directly and via the `FieldFor` selector.
    #[test]
    fn fieldops_generic_over_personality() {
        fn check<F>(f: &F)
        where
            F: FieldOps,
            F::Backend: From<u8> + PartialEq + core::fmt::Debug,
        {
            let a = f.reduce(&F::Backend::from(3u8));
            let b = f.reduce(&F::Backend::from(5u8));
            assert_eq!(f.into_raw(&f.mul(&a, &b)), F::Backend::from(2u8)); // 15 % 13
            assert_eq!(f.into_raw(&f.add(&a, &b)), F::Backend::from(8u8)); // 8
            assert_eq!(f.into_raw(&f.sub(&b, &a)), F::Backend::from(2u8)); // 2
            assert_eq!(
                f.into_raw(&f.exp(&a, &F::Backend::from(3u8))),
                F::Backend::from(1u8)
            ); // 27 % 13
            let inv = f.inv(&a).expect("3 invertible mod 13");
            assert_eq!(f.into_raw(&f.mul(&a, &inv)), F::Backend::from(1u8));
            assert_eq!(f.modulus(), &F::Backend::from(13u8));
        }
        type NctF = FixedUInt<u8, 4>;
        type CtF = FixedUInt<u8, 4, Ct>;
        // direct construction
        check(&FieldView(Field::<NctF>::new(NctF::from(13u8)).unwrap()));
        check(&FieldView(Field::<CtF, Ct>::new(CtF::from(13u8)).unwrap()));
        // via the FieldFor selector
        check(&<NctF as FieldFor>::field(NctF::from(13u8)).unwrap());
        check(&<CtF as FieldFor>::field(CtF::from(13u8)).unwrap());
    }

    // `FieldOps::inv` is a general modular inverse, so it must be correct on a
    // composite (odd) modulus too. The Montgomery backends route to EEA (Nct) /
    // safegcd (Ct), not Fermat — Fermat's `2^(15-2) mod 15 = 2` is wrong;
    // `2 * 8 ≡ 1 (mod 15)`. Schoolbook (EEA) is the oracle.
    #[test]
    fn fieldops_inv_composite_modulus_agrees() {
        type NctF = FixedUInt<u8, 4>;
        type CtF = FixedUInt<u8, 4, Ct>;

        let nct = FieldView(Field::<NctF>::new(NctF::from(15u8)).unwrap());
        let a = nct.reduce(&NctF::from(2u8));
        let inv = nct.inv(&a).expect("2 invertible mod 15");
        assert_eq!(
            nct.into_raw(&nct.mul(&a, &inv)),
            NctF::from(1u8),
            "Nct a·inv"
        );
        assert_eq!(nct.into_raw(&inv), NctF::from(8u8), "Nct inv(2 mod 15)");

        let ct = FieldView(Field::<CtF, Ct>::new(CtF::from(15u8)).unwrap());
        let a = ct.reduce(&CtF::from(2u8));
        let inv = ct.inv(&a).expect("2 invertible mod 15");
        assert_eq!(ct.into_raw(&ct.mul(&a, &inv)), CtF::from(1u8), "Ct a·inv");
        assert_eq!(ct.into_raw(&inv), CtF::from(8u8), "Ct inv(2 mod 15)");

        let sb = SchoolbookField::new(NctF::from(15u8)).unwrap();
        let sa = sb.reduce(&NctF::from(2u8));
        assert_eq!(
            sb.into_raw(&sb.inv(&sa).expect("2 invertible mod 15")),
            NctF::from(8u8),
            "schoolbook inv(2 mod 15)"
        );
    }

    // Multi-word modulus (len 8) held sub-CAP (CAP 16): an ed25519-field /
    // group-order shape (p = 2^255-19). Exercises a multi-word modulus with
    // full-width operands, where a capacity leak would diverge from the
    // CAP==len carrier. Both carriers are HeaplessBigInt so any CAP-dependent
    // arithmetic (not value-dependent) shows up as a diff.
    #[test]
    fn heapless_subcap_multiword_modulus_parity() {
        use fixed_bigint::HeaplessBigInt;
        use modmath_cios::CiosRowOps as _;
        const P: [u32; 8] = [
            0xFFFF_FFED,
            0xFFFF_FFFF,
            0xFFFF_FFFF,
            0xFFFF_FFFF,
            0xFFFF_FFFF,
            0xFFFF_FFFF,
            0xFFFF_FFFF,
            0x7FFF_FFFF,
        ];
        const A: [u32; 8] = [
            0x1234_5678,
            0x9abc_def0,
            0x0f1e_2d3c,
            0x4b5a_6978,
            0x1122_3344,
            0x5566_7788,
            0x99aa_bbcc,
            0x1357_9bdf,
        ];
        const B: [u32; 8] = [
            0xdead_beef,
            0xcafe_babe,
            0xfeed_face,
            0x0bad_c0de,
            0x8899_aabb,
            0xccdd_eeff,
            0x0011_2233,
            0x2468_ace0,
        ];
        type Full = HeaplessBigInt<u32, 8>; // CAP == len
        type Sub = HeaplessBigInt<u32, 16>; // CAP > len (deployment carrier)
        let mfull = Full::from_limbs(P, 8);
        let mut p16 = [0u32; 16];
        p16[..8].copy_from_slice(&P);
        let msub = Sub::from_limbs(p16, 8);
        let full = |a: [u32; 8]| Full::from_limbs(a, 8);
        let sub = |a: [u32; 8]| {
            let mut w = [0u32; 16];
            w[..8].copy_from_slice(&a);
            Sub::from_limbs(w, 8)
        };
        let eq = |a: &Full, b: &Sub| (0..8).all(|i| a.word(i) == b.word(i));
        let eqo = |a: &Option<Full>, b: &Option<Sub>| match (a, b) {
            (Some(x), Some(y)) => eq(x, y),
            (None, None) => true,
            _ => false,
        };
        assert!(
            eq(
                &crate::basic::add(full(A), full(B), mfull),
                &crate::basic::add(sub(A), sub(B), msub)
            ),
            "add"
        );
        assert!(
            eq(
                &crate::basic::sub(full(A), full(B), mfull),
                &crate::basic::sub(sub(A), sub(B), msub)
            ),
            "sub"
        );
        assert!(
            eq(
                &crate::basic::mul(full(A), full(B), mfull),
                &crate::basic::mul(sub(A), sub(B), msub)
            ),
            "mul"
        );
        assert!(
            eq(
                &crate::basic::exp(full(A), full(B), mfull),
                &crate::basic::exp(sub(A), sub(B), msub)
            ),
            "exp"
        );
        assert!(
            eqo(
                &crate::inv::basic_mod_inv(full(A), mfull),
                &crate::inv::basic_mod_inv(sub(A), msub)
            ),
            "basic_inv"
        );
        assert!(
            eqo(
                &crate::inv::strict_mod_inv(full(A), &mfull),
                &crate::inv::strict_mod_inv(sub(A), &msub)
            ),
            "strict_inv"
        );
        let ff: Field<Full> = Field::new(mfull).unwrap();
        let fs: Field<Sub> = Field::new(msub).unwrap();
        assert!(
            eq(
                &ff.into_raw(&ff.mul(&ff.reduce(&full(A)), &ff.reduce(&full(B)))),
                &fs.into_raw(&fs.mul(&fs.reduce(&sub(A)), &fs.reduce(&sub(B)))),
            ),
            "montgomery mul"
        );
        assert!(
            eq(
                &ff.into_raw(&ff.exp(&ff.reduce(&full(A)), &full(B))),
                &fs.into_raw(&fs.exp(&fs.reduce(&sub(A)), &sub(B))),
            ),
            "montgomery exp"
        );
    }

    // CT safegcd inverse where the modulus FILLS the carrier (top bit set):
    // the full-CAP RSA deployment shape (2048-bit N in a 2048-bit carrier),
    // scaled to a 128-bit carrier. Guards the se_shr1 top-bit mask — it must
    // sit at the modulus's top bit, not the low word's. A narrow mask masks
    // every coprime inverse to None at multi-word widths (invisible to the
    // single-word inv tests).
    #[test]
    fn heapless_inv_safegcd_ct_full_cap_modulus() {
        use fixed_bigint::HeaplessBigInt;
        type H = HeaplessBigInt<u32, 4, Ct>; // 128-bit carrier, modulus fills it
        let modulus = H::from_limbs([0x1234_5679, 0x1357_9bdf, 0x2468_ace0, 0x8000_0001], 4);
        let f = FieldCt::new(modulus).unwrap();
        // Powers of two are coprime to any odd modulus; the inverse must exist.
        for v in [2u8, 4, 8, 16, 32] {
            let r = f.reduce(&H::from(v));
            let inv = f.inv_safegcd_ct(&r);
            assert_eq!(inv.is_some().unwrap_u8(), 1, "expected inverse for {v}");
            assert_eq!(
                f.into_raw(&f.mul(&r, &inv.unwrap())),
                H::from(1u8),
                "{v} * inv != 1 in full-cap field"
            );
        }
    }
}
