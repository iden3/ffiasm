#include <gmp.h>
#include <iostream>
#include <vector>

#include "gtest/gtest.h"
#include "bls12_381.hpp"
// Both engines must be usable in one translation unit (a prover that
// dispatches on the zkey's curve includes both).
#include "alt_bn128.hpp"
#include "fft.hpp"

using namespace Bls12381;

namespace {

const char *R_STR =
    "52435875175126190479447740508185965837690552500527637822603658699938581184513";

// Writes the scalar modulus r into a 32-byte little-endian buffer.
void scalarFromDecimal(uint8_t *out, const char *dec) {
    mpz_t e;
    mpz_init_set_str(e, dec, 10);
    for (int i = 0; i < 32; i++) out[i] = 0;
    mpz_export((void *)out, NULL, -1, 8, -1, 0, e);
    mpz_clear(e);
}

// Deterministic pseudo-random scalars below r, so the MSM sees full 255-bit
// scalars rather than the small ones the BN254 tests use.
std::vector<uint8_t> randomScalars(int n, unsigned long seed) {
    std::vector<uint8_t> out(32 * (size_t)n, 0);
    gmp_randstate_t st;
    gmp_randinit_default(st);
    gmp_randseed_ui(st, seed);
    mpz_t r, s;
    mpz_init_set_str(r, R_STR, 10);
    mpz_init(s);
    for (int i = 0; i < n; i++) {
        mpz_urandomm(s, st, r);
        mpz_export((void *)&out[32 * (size_t)i], NULL, -1, 8, -1, 0, s);
    }
    mpz_clear(s);
    mpz_clear(r);
    gmp_randclear(st);
    return out;
}

TEST(bls12_381, g1_coefficientsAreBls12381) {
    // G1: y^2 = x^3 + 4
    F1Element zero, four;
    F1.fromString(zero, "0");
    F1.fromString(four, "4");
    ASSERT_TRUE(F1.eq(G1.a(), zero));
    ASSERT_TRUE(F1.eq(G1.b(), four));
}

TEST(bls12_381, g2_coefficientsAreBls12381) {
    // G2: y^2 = x^3 + 4(1+u), with u^2 = -1
    F2Element zero, b;
    F2.fromString(zero, "0,0");
    F2.fromString(b, "4,4");
    ASSERT_TRUE(F2.eq(G2.a(), zero));
    ASSERT_TRUE(F2.eq(G2.b(), b));
}

TEST(bls12_381, g1_generatorOnCurve) {
    // y^2 = x^3 + a*x + b with the curve's own coefficients
    G1PointAffine &g = G1.oneAffine();
    F1Element lhs, rhs, ax;
    F1.square(lhs, g.y);
    F1.square(rhs, g.x);
    F1.mul(rhs, rhs, g.x);
    F1.mul(ax, G1.a(), g.x);
    F1.add(rhs, rhs, ax);
    F1.add(rhs, rhs, G1.b());
    ASSERT_TRUE(F1.eq(lhs, rhs));
}

TEST(bls12_381, g2_generatorOnCurve) {
    G2PointAffine &g = G2.oneAffine();
    F2Element lhs, rhs, ax;
    F2.square(lhs, g.y);
    F2.square(rhs, g.x);
    F2.mul(rhs, rhs, g.x);
    F2.mul(ax, G2.a(), g.x);
    F2.add(rhs, rhs, ax);
    F2.add(rhs, rhs, G2.b());
    ASSERT_TRUE(F2.eq(lhs, rhs));
}

TEST(bls12_381, g1_minus_g1) {
    G1Point p1;
    G1.sub(p1, G1.one(), G1.one());
    ASSERT_TRUE(G1.isZero(p1));
}

TEST(bls12_381, g1_expToOrder) {
    uint8_t scalar[32];
    scalarFromDecimal(scalar, R_STR);
    G1Point p1;
    G1.mulByScalar(p1, G1.one(), scalar, 32);
    ASSERT_TRUE(G1.isZero(p1));
}

TEST(bls12_381, g2_expToOrder) {
    uint8_t scalar[32];
    scalarFromDecimal(scalar, R_STR);
    G2Point p1;
    G2.mulByScalar(p1, G2.one(), scalar, 32);
    ASSERT_TRUE(G2.isZero(p1));
}

// Reference values computed with ffjavascript 0.3.1 (used by snarkjs):
// G1.toAffine(G1.timesScalar(G1.g, 123456789n)).
TEST(bls12_381, g1_mulMatchesFfjavascript) {
    uint8_t scalar[32];
    scalarFromDecimal(scalar, "123456789");
    G1Point p;
    G1.mulByScalar(p, G1.one(), scalar, 32);
    G1PointAffine pa;
    G1.copy(pa, p);

    F1Element x, y;
    F1.fromString(x, "2398726548468111101219193290920834940736222464024429268547550045380611938393453676886898755127268506185952111884973");
    F1.fromString(y, "3931182635728262213701345663742807413974973798982941856389323478503149319160488543381191888570867118950208272880440");
    ASSERT_TRUE(F1.eq(pa.x, x));
    ASSERT_TRUE(F1.eq(pa.y, y));
}

TEST(bls12_381, g2_mulMatchesFfjavascript) {
    uint8_t scalar[32];
    scalarFromDecimal(scalar, "123456789");
    G2Point p;
    G2.mulByScalar(p, G2.one(), scalar, 32);
    G2PointAffine pa;
    G2.copy(pa, p);

    F2Element x, y;
    F2.fromString(x,
        "3001337265776874058703906309020659156395371186340601366468864554406965743757442940742228138089167200124655883535737,"
        "2525559538716047046890777461534821308432177008484975993118524273691447772771239299105206769686551591451825595491128");
    F2.fromString(y,
        "2292981875892728306088487013280954490995542748997589294109819411689308408082884061696927442374573320650433187204966,"
        "3389206691660298708609050970486720136535214120805284576185817577388265003925349293065988063435798715952534980149802");
    ASSERT_TRUE(F2.eq(pa.x, x));
    ASSERT_TRUE(F2.eq(pa.y, y));
}

TEST(bls12_381, g1_multiExpMSM_fullScalars) {
    const int n = 3000;
    std::vector<uint8_t> scalars = randomScalars(n, 1);
    std::vector<G1PointAffine> bases(n);
    G1.copy(bases[0], G1.one());
    for (int i = 1; i < n; i++) G1.add(bases[i], bases[i-1], G1.one());

    G1Point msm;
    G1.multiMulByScalarMSM(msm, bases.data(), scalars.data(), 32, n);

    G1Point naive, term;
    G1.copy(naive, G1.zero());
    for (int i = 0; i < n; i++) {
        G1.mulByScalar(term, bases[i], &scalars[32 * (size_t)i], 32);
        G1.add(naive, naive, term);
    }
    ASSERT_TRUE(G1.eq(msm, naive));
}

TEST(bls12_381, g2_multiExpMSM_fullScalars) {
    const int n = 500;
    std::vector<uint8_t> scalars = randomScalars(n, 2);
    std::vector<G2PointAffine> bases(n);
    G2.copy(bases[0], G2.one());
    for (int i = 1; i < n; i++) G2.add(bases[i], bases[i-1], G2.one());

    G2Point msm;
    G2.multiMulByScalarMSM(msm, bases.data(), scalars.data(), 32, n);

    G2Point naive, term;
    G2.copy(naive, G2.zero());
    for (int i = 0; i < n; i++) {
        G2.mulByScalar(term, bases[i], &scalars[32 * (size_t)i], 32);
        G2.add(naive, naive, term);
    }
    ASSERT_TRUE(G2.eq(msm, naive));
}

// The Groth16 prover's H computation only matches snarkjs zkeys if both pick
// the same roots of unity. Reference: ffjavascript Fr.w[10].
TEST(bls12_381, fftRootMatchesFfjavascript) {
    FFT<Engine::Fr> fft(1 << 10);
    Bls12381::FrElement w;
    Fr.fromString(w, "21328829733576761151404230261968752855781179864716879432436835449516750606329");
    ASSERT_TRUE(Fr.eq(fft.root(10, 1), w));
}

TEST(bls12_381, fftRoundTrip) {
    const int n = 1 << 10;
    std::vector<Bls12381::FrElement> a(n);
    for (int i = 0; i < n; i++) Fr.fromUI(a[i], i + 1);

    FFT<Engine::Fr> fft(n);
    fft.fft(a.data(), n);
    fft.ifft(a.data(), n);

    Bls12381::FrElement aux;
    for (int i = 0; i < n; i++) {
        Fr.fromUI(aux, i + 1);
        ASSERT_TRUE(Fr.eq(a[i], aux));
    }
}

// Provers cast zkey sections straight to these types, so their sizes must
// match the zkey's n8q / n8r for each curve.
TEST(bls12_381, elementSizesMatchZkeyLayout) {
    ASSERT_EQ(sizeof(Bls12381::F1Element), 48u);
    ASSERT_EQ(sizeof(Bls12381::FrElement), 32u);
    ASSERT_EQ(sizeof(Bls12381::G1PointAffine), 96u);
    ASSERT_EQ(sizeof(Bls12381::G2PointAffine), 192u);
    ASSERT_EQ(sizeof(AltBn128::F1Element), 32u);
    ASSERT_EQ(sizeof(AltBn128::G1PointAffine), 64u);
}

TEST(bls12_381, engineMatchesGlobals) {
    Engine &E = Engine::engine;
    ASSERT_TRUE(E.g1.eq(E.g1.one(), G1.one()));
    ASSERT_TRUE(E.g2.eq(E.g2.one(), G2.one()));
}

}  // namespace

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  return RUN_ALL_TESTS();
}
