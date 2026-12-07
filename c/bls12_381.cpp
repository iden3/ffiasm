#include "bls12_381.hpp"

namespace Bls12381 {

RawBls12381Fq F1;
F2Field<RawBls12381Fq> F2("-1");
F6Field<F2Field<RawBls12381Fq>> F6(towerParams().f6);
F12Field<F6Field<F2Field<RawBls12381Fq>>> F12(towerParams());
RawBls12381Fr Fr;
Curve<RawBls12381Fq> G1(F1, BLS12_381_G1_A, BLS12_381_G1_B, BLS12_381_G1_GX, BLS12_381_G1_GY);
Curve< F2Field<RawBls12381Fq> > G2(F2, BLS12_381_G2_A, BLS12_381_G2_B, BLS12_381_G2_GX, BLS12_381_G2_GY);

Engine Engine::engine;

} // namespace
