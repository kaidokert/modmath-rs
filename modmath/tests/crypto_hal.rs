#![cfg(feature = "krabi-crypto-hal")]

use const_num_traits::{Ct, HasPersonality, Nct};
use fixed_bigint::{FixedUInt, HeaplessBigInt};
use krabi_crypto_hal::alg::PublicExp;
use krabi_crypto_hal::{Error as _, ErrorKind, ModExp};
use modmath::{CtCarrier, SoftModExp};

type Fixed = FixedUInt<u32, 8, Nct>;
type FixedCt = FixedUInt<u32, 8, Ct>;
type Heapless = HeaplessBigInt<u32, 8, Nct>;
type HeaplessCt = HeaplessBigInt<u32, 8, Ct>;

// Textbook RSA: n = 61 * 53, e = 17, d = 2753.
const N: [u8; 2] = [0x0c, 0xa1];
const E: [u8; 1] = [17];
const D: [u8; 2] = [0x0a, 0xc1];
const M: [u8; 2] = [0x00, 65];
const C: [u8; 2] = [0x0a, 0xe6];

// 2^255 - 19, and 2^(p-1) mod p = 1.
const P25519: [u8; 32] = {
    let mut p = [0xff; 32];
    p[0] = 0x7f;
    p[31] = 0xed;
    p
};
const P25519_MINUS_1: [u8; 32] = {
    let mut p = P25519;
    p[31] = 0xec;
    p
};

// The P-256 prime: top bit set, so twice the modulus overflows the carrier.
const P256: [u8; 32] = [
    0xff, 0xff, 0xff, 0xff, 0x00, 0x00, 0x00, 0x01, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff,
];
const P256_MINUS_1: [u8; 32] = {
    let mut p = P256;
    p[31] = 0xfe;
    p
};

// Seven octets: two words on a 32-bit carrier, the top one partial.
const ODD7: [u8; 7] = [0xc9, 0x0f, 0xda, 0xa2, 0x21, 0x68, 0xc3];
const ODD7_BASE: [u8; 5] = [0x01, 0x23, 0x45, 0x67, 0x89];
const ODD7_EXP: [u8; 7] = [0x88, 0x99, 0xaa, 0xbb, 0xcc, 0xdd, 0xee];
const ODD7_POWER: [u8; 7] = [0x43, 0xc3, 0x2f, 0x85, 0xe1, 0x8b, 0xdc];

fn public<T>(base: &[u8], exponent: &[u8], modulus: &[u8], out: &mut [u8]) -> Result<(), ErrorKind>
where
    SoftModExp<T>: ModExp<PublicExp>,
{
    SoftModExp::<T>::new()
        .exp(base, exponent, modulus, out)
        .map_err(|e| e.kind())
}

#[test]
fn machine_is_copy_and_debug_for_any_carrier() {
    struct Opaque;
    let machine = SoftModExp::<Opaque>::new();
    let copy = machine;
    assert_eq!(format!("{machine:?}{copy:?}"), "SoftModExpSoftModExp");
}

fn secret<T>(base: &[u8], exponent: &[u8], modulus: &[u8], out: &mut [u8]) -> Result<(), ErrorKind>
where
    T: HasPersonality<P = Ct> + CtCarrier,
{
    SoftModExp::<T>::new().exp_secret(base, exponent, modulus, out)
}

macro_rules! public_cases {
    ($($name:ident: $carrier:ty),+) => {$(
        mod $name {
            use super::*;

            #[test]
            fn rsa_round_trip() {
                let mut out = [0u8; 2];
                public::<$carrier>(&M, &E, &N, &mut out).unwrap();
                assert_eq!(out, C);
                public::<$carrier>(&C, &D, &N, &mut out).unwrap();
                assert_eq!(out, M);
            }

            #[test]
            fn full_width_modulus() {
                let mut out = [0u8; 32];
                public::<$carrier>(&[2], &P25519_MINUS_1, &P25519, &mut out).unwrap();
                let mut one = [0u8; 32];
                one[31] = 1;
                assert_eq!(out, one);
            }

            #[test]
            fn modulus_with_top_bit_set() {
                let mut out = [0u8; 32];
                public::<$carrier>(&[2], &P256_MINUS_1, &P256, &mut out).unwrap();
                let mut one = [0u8; 32];
                one[31] = 1;
                assert_eq!(out, one);
            }

            #[test]
            fn modulus_ending_in_a_partial_word() {
                let mut out = [0u8; 7];
                public::<$carrier>(&ODD7_BASE, &ODD7_EXP, &ODD7, &mut out).unwrap();
                assert_eq!(out, ODD7_POWER);
                public::<$carrier>(&ODD7_BASE, &[0x01, 0x00, 0x01], &ODD7, &mut out).unwrap();
                assert_eq!(out, [0x00, 0x41, 0x84, 0x61, 0xc7, 0xae, 0xd7]);
            }

            #[test]
            fn short_base_and_exponent() {
                let mut out = [0u8; 32];
                public::<$carrier>(&[3], &[5], &P25519, &mut out).unwrap();
                let mut expected = [0u8; 32];
                expected[31] = 243;
                assert_eq!(out, expected);
            }

            #[test]
            fn exponent_not_below_the_modulus() {
                let mut out = [0u8; 2];
                public::<$carrier>(&[65], &[0xff, 0xff], &N, &mut out).unwrap();
                assert_eq!(out, [0x02, 0x61]);
                // 2^256 - 1 = 2 * (p - 1) + 39.
                let mut wide = [0u8; 32];
                public::<$carrier>(&[2], &[0xff; 32], &P25519, &mut wide).unwrap();
                let mut expected = [0u8; 32];
                expected[27] = 0x80;
                assert_eq!(wide, expected);
            }

            #[test]
            fn zero_exponent_and_zero_base() {
                let mut out = [0xaa; 2];
                public::<$carrier>(&[7], &[0], &N, &mut out).unwrap();
                assert_eq!(out, [0, 1]);
                public::<$carrier>(&[0], &[5], &N, &mut out).unwrap();
                assert_eq!(out, [0, 0]);
                public::<$carrier>(&[0], &[0], &N, &mut out).unwrap();
                assert_eq!(out, [0, 1]);
            }

            #[test]
            fn length_errors_come_first() {
                let mut out = [0u8; 2];
                let run = |b: &[u8], e: &[u8], n: &[u8], out: &mut [u8]| {
                    public::<$carrier>(b, e, n, out)
                };
                assert_eq!(run(&M, &E, &[], &mut out), Err(ErrorKind::Length));
                assert_eq!(run(&[], &E, &N, &mut out), Err(ErrorKind::Length));
                assert_eq!(run(&M, &[], &N, &mut out), Err(ErrorKind::Length));
                assert_eq!(run(&[0, 0, 65], &E, &N, &mut out), Err(ErrorKind::Length));
                assert_eq!(run(&M, &[0, 0, 17], &N, &mut out), Err(ErrorKind::Length));
                assert_eq!(run(&M, &E, &N, &mut [0u8; 3]), Err(ErrorKind::Length));
                // An even modulus with a wrong-sized `out` is a length error.
                assert_eq!(run(&M, &E, &[0x0c, 0xa0], &mut [0u8; 3]), Err(ErrorKind::Length));
                // One octet more than the carrier holds.
                let wide = [0xffu8; 33];
                assert_eq!(run(&M, &E, &wide, &mut [0u8; 33]), Err(ErrorKind::Length));
            }

            #[test]
            fn value_errors() {
                let mut out = [0u8; 2];
                let run = |b: &[u8], n: &[u8], out: &mut [u8]| public::<$carrier>(b, &E, n, out);
                assert_eq!(run(&M, &[0x0c, 0xa0], &mut out), Err(ErrorKind::InvalidInput));
                assert_eq!(run(&M, &[0x00, 0xa1], &mut out), Err(ErrorKind::InvalidInput));
                assert_eq!(run(&N, &N, &mut out), Err(ErrorKind::InvalidInput));
                assert_eq!(run(&[0], &[1], &mut [0u8; 1]), Err(ErrorKind::InvalidInput));
                run(&[2], &[3], &mut [0u8; 1]).unwrap();
            }
        }
    )+};
}

public_cases!(fixed: Fixed, fixed_ct: FixedCt, heapless: Heapless, heapless_ct: HeaplessCt);

macro_rules! secret_cases {
    ($($name:ident: $carrier:ty),+) => {$(
        mod $name {
            use super::*;

            #[test]
            fn rsa_private_operation() {
                let mut out = [0u8; 2];
                secret::<$carrier>(&C, &D, &N, &mut out).unwrap();
                assert_eq!(out, M);
            }

            #[test]
            fn agrees_with_the_public_kind() {
                let mut a = [0u8; 32];
                let mut b = [0u8; 32];
                secret::<$carrier>(&[0x12, 0x34], &P25519_MINUS_1[1..], &P25519, &mut a).unwrap();
                public::<$carrier>(&[0x12, 0x34], &P25519_MINUS_1[1..], &P25519, &mut b).unwrap();
                assert_eq!(a, b);
            }

            #[test]
            fn modulus_with_top_bit_set() {
                let mut out = [0u8; 32];
                secret::<$carrier>(&[2], &P256_MINUS_1, &P256, &mut out).unwrap();
                let mut one = [0u8; 32];
                one[31] = 1;
                assert_eq!(out, one);
            }

            #[test]
            fn modulus_ending_in_a_partial_word() {
                let mut out = [0u8; 7];
                secret::<$carrier>(&ODD7_BASE, &ODD7_EXP, &ODD7, &mut out).unwrap();
                assert_eq!(out, ODD7_POWER);
            }

            #[test]
            fn short_base_and_exponent() {
                let mut out = [0u8; 32];
                secret::<$carrier>(&[3], &[5], &P25519, &mut out).unwrap();
                let mut expected = [0u8; 32];
                expected[31] = 243;
                assert_eq!(out, expected);
            }

            #[test]
            fn exponent_not_below_the_modulus() {
                let mut out = [0u8; 2];
                secret::<$carrier>(&[65], &[0xff, 0xff], &N, &mut out).unwrap();
                assert_eq!(out, [0x02, 0x61]);
            }

            #[test]
            fn zero_exponent_and_zero_base() {
                let mut out = [0xaa; 2];
                secret::<$carrier>(&[7], &[0], &N, &mut out).unwrap();
                assert_eq!(out, [0, 1]);
                secret::<$carrier>(&[0], &[0], &N, &mut out).unwrap();
                assert_eq!(out, [0, 1]);
            }

            #[test]
            fn errors() {
                let mut out = [0u8; 2];
                let run = |b: &[u8], e: &[u8], n: &[u8], out: &mut [u8]| {
                    secret::<$carrier>(b, e, n, out)
                };
                assert_eq!(run(&[], &D, &N, &mut out), Err(ErrorKind::Length));
                assert_eq!(run(&C, &[], &N, &mut out), Err(ErrorKind::Length));
                assert_eq!(run(&C, &[0, 0x0a, 0xc1], &N, &mut out), Err(ErrorKind::Length));
                assert_eq!(run(&C, &D, &N, &mut [0u8; 1]), Err(ErrorKind::Length));
                let wide = [0xffu8; 33];
                assert_eq!(run(&C, &D, &wide, &mut [0u8; 33]), Err(ErrorKind::Length));
                assert_eq!(run(&C, &D, &[0x00, 0xa1], &mut out), Err(ErrorKind::InvalidInput));
                assert_eq!(run(&C, &D, &[0x0c, 0xa0], &mut out), Err(ErrorKind::InvalidInput));
                assert_eq!(run(&[0], &[1], &[1], &mut [0u8; 1]), Err(ErrorKind::InvalidInput));
            }

            // Whether a base is below the modulus must not show: the modulus
            // can be a secret prime.
            #[test]
            fn base_not_below_the_modulus_is_reduced() {
                let mut out = [0xaa; 2];
                secret::<$carrier>(&N, &D, &N, &mut out).unwrap();
                assert_eq!(out, [0, 0]);
                let mut reduced = [0u8; 2];
                secret::<$carrier>(&[0xff, 0xff], &D, &N, &mut out).unwrap();
                // 0xffff mod 3233 = 875.
                secret::<$carrier>(&[0x03, 0x6b], &D, &N, &mut reduced).unwrap();
                assert_eq!(out, reduced);

                // The widest base the length check admits, just below R.
                let mut out = [0u8; 32];
                secret::<$carrier>(&[0xff; 32], &[3], &P256, &mut out).unwrap();
                // (2^256 - 1)^3 mod P-256.
                let expected = [
                    0x00, 0x00, 0x00, 0x0c, 0x00, 0x00, 0x00, 0x04, 0x00, 0x00, 0x00, 0x05, 0xff,
                    0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xf6, 0xff, 0xff, 0xff, 0xfa, 0xff, 0xff,
                    0xff, 0xfd, 0x00, 0x00, 0x00, 0x03,
                ];
                assert_eq!(out, expected);
            }
        }
    )+};
}

secret_cases!(secret_fixed: FixedCt, secret_heapless: HeaplessCt);
