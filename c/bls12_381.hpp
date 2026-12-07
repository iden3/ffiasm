#ifndef BLS12_381_HPP
#define BLS12_381_HPP

#include "bls12381fq.hpp"
#include "bls12381fr.hpp"
#include "f2field.hpp"
#include "curve.hpp"
#include <string>

// BLS12-381 engine for proving.
//
// It provides the base field, its quadratic extension, the scalar field and
// both groups, which is everything the Groth16 prover uses. The F6/F12 tower
// needed for pairings is deliberately absent: F6Field/F12Field currently embed
// BN254 Frobenius constants and non-residue, so a pairing over this engine
// must fail to compile rather than silently compute wrong results.
namespace Bls12381 {

    typedef RawBls12381Fq::Element F1Element;
    typedef F2Field<RawBls12381Fq>::Element F2Element;
    typedef RawBls12381Fr::Element FrElement;
    typedef Curve<RawBls12381Fq>::Point G1Point;
    typedef Curve<RawBls12381Fq>::PointAffine G1PointAffine;
    typedef Curve< F2Field<RawBls12381Fq> >::Point G2Point;
    typedef Curve< F2Field<RawBls12381Fq> >::PointAffine G2PointAffine;

    extern RawBls12381Fq F1;
    extern F2Field<RawBls12381Fq> F2;
    extern RawBls12381Fr Fr;
    extern Curve<RawBls12381Fq> G1;
    extern Curve< F2Field<RawBls12381Fq> > G2;

    // G1: y^2 = x^3 + 4, G2: y^2 = x^3 + 4(1+u) over Fq2 = Fq[u]/(u^2+1).
    // Generators as in ffjavascript/wasmcurves (and the IETF pairing draft).
    #define BLS12_381_G1_A  "0"
    #define BLS12_381_G1_B  "4"
    #define BLS12_381_G1_GX "3685416753713387016781088315183077757961620795782546409894578378688607592378376318836054947676345821548104185464507"
    #define BLS12_381_G1_GY "1339506544944476473020471379941921221584933875938349620426543736416511423956333506472724655353366534992391756441569"
    #define BLS12_381_G2_A  "0,0"
    #define BLS12_381_G2_B  "4,4"
    #define BLS12_381_G2_GX \
        "352701069587466618187139116011060144890029952792775240219908644239793785735715026873347600343865175952761926303160," \
        "3059144344244213709971259814753781636986470325476647558659373206291635324768958432433509563104347017837885763365758"
    #define BLS12_381_G2_GY \
        "1985150602287291935568054521177171638300868978215655730859378665066344726373823718423869104263333984641494340347905," \
        "927553665492332455747201965776037880757740193453592970025027978793976877002675564980949289727957565575433344219582"

    class Engine {
    public:

        typedef RawBls12381Fq F1;
        typedef F2Field<RawBls12381Fq> F2;
        typedef RawBls12381Fr Fr;
        typedef Curve<RawBls12381Fq> G1;
        typedef Curve< F2Field<RawBls12381Fq> > G2;

        F1 f1;
        F2 f2;
        Fr fr;
        G1 g1;
        G2 g2;

        Engine() :
            f1(),
            f2("-1"),
            fr(),
            g1(f1, BLS12_381_G1_A, BLS12_381_G1_B, BLS12_381_G1_GX, BLS12_381_G1_GY),
            g2(f2, BLS12_381_G2_A, BLS12_381_G2_B, BLS12_381_G2_GX, BLS12_381_G2_GY) {}

        typedef F1::Element F1Element;
        typedef F2::Element F2Element;
        typedef Fr::Element FrElement;
        typedef G1::Point G1Point;
        typedef G1::PointAffine G1PointAffine;
        typedef G2::Point G2Point;
        typedef G2::PointAffine G2PointAffine;

        static Engine engine;
    };

}  // Namespace

#endif
