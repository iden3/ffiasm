#ifndef FFIASM_F12FIELD_HPP
#define FFIASM_F12FIELD_HPP

#include <string>
#include "f6field.hpp"

// The curve-specific constants of Fq12 = Fq6[w]/(w^2 - v), in the format of
// F6FieldParams.
struct F12FieldParams {
    F6FieldParams f6;
    const char *xiToPMinus1Over6;           // xi^((p-1)/6), in Fq2
    const char *xiToPSquaredMinus1Over6;    // xi^((p^2-1)/6), in Fq

    // BN254 (alt_bn128): xi = 9 + u. The default.
    static F12FieldParams bn254() {
        F12FieldParams p = {
            F6FieldParams::bn254(),
            "8376118865763821496583973867626364092589906065868298776909617916018768340080,"
            "16469823323077808223889137241176536799009286646108169935659301613961712198316",
            "21888242871839275220042445260109153167277707414472061641714758635765020556617"
        };
        return p;
    }
};

template <typename BaseField>
class F12Field {

public:
    struct Element {
        typename BaseField::Element x;
        typename BaseField::Element y;
    };

    BaseField F;

private:
    Element fOne;
    Element fZero;
    Element fNegOne;
    typename BaseField::BaseElement xiToPMinus1Over6;
    typename BaseField::Base::BaseElement xiToPSquaredMinus1Over6;

    void initField();
public:

    F12Field();
    explicit F12Field(const F12FieldParams &params);

    Element &zero() { return fZero; }
    Element &one() { return fOne; }
    Element &negOne() { return fNegOne; }

    void copy(Element &r, Element &a);
    void add(Element &r, Element &a, Element &b);
    void sub(Element &r, Element &a, Element &b);
    void neg(Element &r, Element &a);
    void conjugate(Element &r, Element &a);
    void mul(Element &r, Element &a, Element &b);
    void mulScalar(Element &r, Element &a, typename BaseField::Element &b);
    void exp(Element &r, Element &a, uint8_t* scalar, unsigned int scalarSize);
    void square(Element &r, Element &a);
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

#include "f12field.cpp"

#endif // FFIASM_F12FIELD_HPP
