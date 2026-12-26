#ifndef FFT_H
#define FFT_H

#include <cstdint>

template <typename Field>
class FFT {
    Field f;
    typedef typename Field::Element Element;

    uint32_t s;
    Element nqr;
    Element *roots;
    Element *powTwoInv;
    ThreadPool &threadPool;

    void reversePermutationInnerLoop(Element *a, uint64_t from, uint64_t to, uint32_t domainPow);
    void reversePermutation(Element *a, uint64_t n);
    void fftInnerLoop(Element *a, uint64_t from, uint64_t to, uint32_t s);
    void finalInverseInner(Element *a, uint64_t from, uint64_t to, uint32_t domainPow);

public:

    FFT(uint64_t maxDomainSize, uint32_t _nThreads = 0);
    ~FFT();
    void fft(Element *a, uint64_t n );
    void ifft(Element *a, uint64_t n );

    // Permutation-free pair: ifftDIFNatToRev takes natural order and leaves
    // the (unscaled by 1/n!) inverse transform in bit-reversed order;
    // fftDITRevToNat takes bit-reversed order and leaves the forward
    // transform in natural order. Chaining them with a pointwise pass in
    // between (indexed through BR) round-trips to natural order without any
    // bit-reversal permutation of the data.
    void ifftDIFNatToRev(Element *a, uint64_t n);
    void fftDITRevToNat(Element *a, uint64_t n);

    uint32_t log2(uint64_t n);
    // The tables may be shared between provers, so the accessors hand out
    // read-only references: nothing downstream may write a root in place.
    inline const Element &root(uint32_t domainPow, uint64_t idx) const { return roots[ idx << (s-domainPow)]; }

    // Primitive 2^(s+extraPow)-th root of unity — an order finer than the
    // table covers (e.g. the omega_2n of a coset shift, without paying for
    // a table twice the transform size). Requires s+extraPow within the
    // field's 2-adicity.
    void higherRootOfUnity(Element &r, uint32_t extraPow);
    inline const Element &rootInv(uint32_t domainPow, uint64_t idx) const {
        return roots[ idx == 0 ? 0 : ((((uint64_t)1 << domainPow) - idx) << (s-domainPow)) ];
    }
    inline const Element &nInv(uint32_t domainPow) const { return powTwoInv[domainPow]; }

    void printVector(Element *a, uint64_t n );

};

#include "fft.cpp"

#endif // FFT_H
