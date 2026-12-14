#ifndef FFIASM_F6FIELD_HPP
#define FFIASM_F6FIELD_HPP

#include <string>

// The curve-specific constants of Fq6 = Fq2[v]/(v^3 - xi), with xi = xiA + u
// and u^2 = -1. Fq2 values are decimal strings "a,b" for a + b*u; Fq values
// are plain decimal strings.
struct F6FieldParams {
    unsigned xiA;
    const char *xiToPMinus1Over3;           // xi^((p-1)/3), in Fq2
    const char *xiTo2PMinus2Over3;          // xi^(2(p-1)/3), in Fq2
    const char *xiToPSquaredMinus1Over3;    // xi^((p^2-1)/3), in Fq
    const char *xiTo2PSquaredMinus2Over3;   // xi^(2(p^2-1)/3), in Fq

    // BN254 (alt_bn128): xi = 9 + u. The default.
    static F6FieldParams bn254() {
        F6FieldParams p = {
            9,
            "21575463638280843010398324269430826099269044274347216827212613867836435027261,"
            "10307601595873709700152284273816112264069230130616436755625194854815875713954",
            "2581911344467009335267311115468803099551665605076196740867805258568234346338,"
            "19937756971775647987995932169929341994314640652964949448313374472400716661030",
            "21888242871839275220042445260109153167277707414472061641714758635765020556616",
            "2203960485148121921418603742825762020974279258880205651966"
        };
        return p;
    }
};

template <typename BaseField>
class F6Field {

public:
    struct Element {
        typename BaseField::Element x;
        typename BaseField::Element y;
        typename BaseField::Element z;
    };

    BaseField F;

    typedef BaseField Base;
    typedef typename BaseField::Element BaseElement;

private:
    Element fOne;
    Element fZero;
    Element fNegOne;
    unsigned xiA;
    typename BaseField::Element xiTo2PMinus2Over3;
    typename BaseField::Element xiToPMinus1Over3;
    typename BaseField::BaseElement xiTo2PSquaredMinus2Over3;
    typename BaseField::BaseElement xiToPSquaredMinus1Over3;

    void initField();
    void mulXi(typename BaseField::Element &r, typename BaseField::Element &a);
public:

    F6Field();
    explicit F6Field(const F6FieldParams &params);

    Element &zero() { return fZero; }
    Element &one() { return fOne; }
    Element &negOne() { return fNegOne; }

    void copy(Element &r, Element &a);
    void add(Element &r, Element &a, Element &b);
    void sub(Element &r, Element &a, Element &b);
    void neg(Element &r, Element &a);
    void mul(Element &r, Element &a, Element &b);
    void mulScalar(Element &r, Element &a, typename BaseField::Element &b);
    void mulTau(Element &r, Element &a);
    void mulGFP(Element &r,Element &a, typename BaseField::BaseElement& b);
    void square(Element &r, Element &a);
    void dbl(Element &r, Element &a);
    void Frobenius(Element &r, Element &a);
    void FrobeniusP2(Element &r, Element &a);
    void inv(Element &r, Element &a);
    void div(Element &r, Element &a, Element &b);
    bool isZero(Element &a);
    bool isOne(Element &a);
    bool eq(Element &a, Element &b);

    void fromString(Element &r, std::string s);
    std::string toString(Element &a, uint32_t radix = 10);

};

#include "f6field.cpp"

#endif // FFIASM_F6FIELD_HPP
