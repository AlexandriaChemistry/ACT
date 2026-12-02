/*
 * This source file is part of the Alexandria Chemistry Toolkit.
 *
 * Copyright (C) 2026
 *
 * Developers:
 *             Mohammad Mehdi Ghahremanpour,
 *             Julian Marrades,
 *             Marie-Madeleine Walz,
 *             Paul J. van Maaren,
 *             David van der Spoel (Project leader)
 *
 * This program is free software; you can redistribute it and/or
 * modify it under the terms of the GNU General Public License
 * as published by the Free Software Foundation; either version 2
 * of the License, or (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program; if not, write to the Free Software
 * Foundation, Inc., 51 Franklin Street, Fifth Floor,
 * Boston, MA  02110-1301, USA.
 */
/*! \internal \brief
 * SIMD primitives in double and single precision for x86 AVX2 with FMA.
 *
 * A SimdDouble holds four doubles, a SimdFloat eight floats. This is the best choice for processors
 * that have AVX2 but not AVX-512, like AMD Zen 2 and Zen 3 (for instance
 * EPYC 7xx2 and 7xx3) and Intel processors before Skylake-X. The
 * interface is the same as in simd_neon.h. Do not include this file
 * directly, but simd_math.h.
 * \author David van der Spoel <david.vanderspoel@icm.uu.se>
 */
#ifndef ACT_FORCES_SIMD_AVX2_H
#define ACT_FORCES_SIMD_AVX2_H

#include <cstddef>
#include <cstdint>
#include <immintrin.h>

namespace alexandria
{

namespace simd
{

//! Number of doubles in a SimdDouble
constexpr size_t simdWidth = 4;

/*! \brief Default unroll factor of the loops over conformations of pair interactions
 * See computePairConformations, it can be changed with the CMake option
 * ACT_PAIR_UNROLL for benchmarking.
 */
constexpr size_t pairUnrollDefault = 4;

//! Four doubles
class SimdDouble
{
public:
    //! The data
    __m256d v;
    //! Uninitialized
    SimdDouble() = default;
    /*! \brief Set all elements to a
     * \param[in] a The value
     */
    SimdDouble(double a) : v(_mm256_set1_pd(a)) {}
    /*! \brief From AVX type
     * \param[in] a The AVX vector
     */
    explicit SimdDouble(__m256d a) : v(a) {}
};

//! Four booleans, the result of comparing SimdDoubles
class SimdBool
{
public:
    //! The data, all bits set for true
    __m256d v;
    /*! \brief From AVX type
     * \param[in] a The AVX vector
     */
    explicit SimdBool(__m256d a) : v(a) {}
};

//! Load four doubles from memory
static inline SimdDouble load(const double *p) { return SimdDouble(_mm256_loadu_pd(p)); }

//! Store four doubles to memory
static inline void store(double *p, SimdDouble a) { _mm256_storeu_pd(p, a.v); }

//! \return a + b, element-wise
static inline SimdDouble operator+(SimdDouble a, SimdDouble b) { return SimdDouble(_mm256_add_pd(a.v, b.v)); }
//! \return a - b, element-wise
static inline SimdDouble operator-(SimdDouble a, SimdDouble b) { return SimdDouble(_mm256_sub_pd(a.v, b.v)); }
//! \return a * b, element-wise
static inline SimdDouble operator*(SimdDouble a, SimdDouble b) { return SimdDouble(_mm256_mul_pd(a.v, b.v)); }
//! \return a / b, element-wise
static inline SimdDouble operator/(SimdDouble a, SimdDouble b) { return SimdDouble(_mm256_div_pd(a.v, b.v)); }
//! Flip the sign bit, such that -0 is correct as well
static inline SimdDouble operator-(SimdDouble a) { return SimdDouble(_mm256_xor_pd(a.v, _mm256_set1_pd(-0.0))); }
//! Add b to a element-wise, \return a
static inline SimdDouble &operator+=(SimdDouble &a, SimdDouble b) { a = a + b; return a; }
//! Subtract b from a element-wise, \return a
static inline SimdDouble &operator-=(SimdDouble &a, SimdDouble b) { a = a - b; return a; }
//! Multiply a by b element-wise, \return a
static inline SimdDouble &operator*=(SimdDouble &a, SimdDouble b) { a = a * b; return a; }

//! \return a < b, element-wise
static inline SimdBool operator<(SimdDouble a, SimdDouble b) { return SimdBool(_mm256_cmp_pd(a.v, b.v, _CMP_LT_OQ)); }
//! \return a > b, element-wise
static inline SimdBool operator>(SimdDouble a, SimdDouble b) { return SimdBool(_mm256_cmp_pd(a.v, b.v, _CMP_GT_OQ)); }
//! \return Logical and of a and b, element-wise
static inline SimdBool operator&&(SimdBool a, SimdBool b) { return SimdBool(_mm256_and_pd(a.v, b.v)); }
//! \return Logical not of a, element-wise
static inline SimdBool operator!(SimdBool a)
{
    return SimdBool(_mm256_xor_pd(a.v, _mm256_castsi256_pd(_mm256_set1_epi64x(-1))));
}

//! \return a*b + c
static inline SimdDouble fma(SimdDouble a, SimdDouble b, SimdDouble c) { return SimdDouble(_mm256_fmadd_pd(a.v, b.v, c.v)); }

//! \return a where m is true, b otherwise
static inline SimdDouble select(SimdBool m, SimdDouble a, SimdDouble b) { return SimdDouble(_mm256_blendv_pd(b.v, a.v, m.v)); }

//! \return Element-wise minimum of a and b
static inline SimdDouble min(SimdDouble a, SimdDouble b) { return SimdDouble(_mm256_min_pd(a.v, b.v)); }
//! \return Element-wise maximum of a and b
static inline SimdDouble max(SimdDouble a, SimdDouble b) { return SimdDouble(_mm256_max_pd(a.v, b.v)); }
//! Clear the sign bit
static inline SimdDouble abs(SimdDouble a) { return SimdDouble(_mm256_andnot_pd(_mm256_set1_pd(-0.0), a.v)); }
//! \return Element-wise a rounded down to an integer value
static inline SimdDouble floor(SimdDouble a) { return SimdDouble(_mm256_floor_pd(a.v)); }
//! \return Element-wise square root of a
static inline SimdDouble sqrt(SimdDouble a) { return SimdDouble(_mm256_sqrt_pd(a.v)); }

/*! \brief Power of two
 * \param[in] n Integer values from -1022 to 1023
 * \return 2^n, made by putting n in the exponent bits
 */
static inline SimdDouble pow2(SimdDouble n)
{
    // Converting to 64-bit integers directly needs AVX-512, so go via 32 bits
    __m256i n64  = _mm256_cvtepi32_epi64(_mm256_cvtpd_epi32(n.v));
    __m256i bits = _mm256_slli_epi64(_mm256_add_epi64(n64, _mm256_set1_epi64x(1023)), 52);
    return SimdDouble(_mm256_castsi256_pd(bits));
}

/*! \brief Split a number into its mantissa and exponent, as std::frexp
 * \param[in]  a A positive normal number
 * \param[out] e The exponent
 * \return the mantissa m, with a = m 2^e and 1/2 <= m < 1
 */
static inline SimdDouble frexp(SimdDouble a, SimdDouble *e)
{
    const __m256i bits  = _mm256_castpd_si256(a.v);
    // The biased exponent as the mantissa of 2^52, which is then subtracted
    const __m256i magic = _mm256_set1_epi64x(0x4330000000000000LL);
    const __m256d ex    = _mm256_sub_pd(_mm256_castsi256_pd(_mm256_or_si256(_mm256_srli_epi64(bits, 52), magic)),
                                        _mm256_set1_pd(4503599627370496.0 + 1022.0));
    *e = SimdDouble(ex);
    const __m256i m = _mm256_or_si256(_mm256_and_si256(bits, _mm256_set1_epi64x(0x000fffffffffffffLL)),
                                      _mm256_set1_epi64x(0x3fe0000000000000LL));
    return SimdDouble(_mm256_castsi256_pd(m));
}

//! Number of floats in a SimdFloat
constexpr size_t simdFloatWidth = 8;

//! Eight floats
class SimdFloat
{
public:
    //! The data
    __m256 v;
    //! Uninitialized
    SimdFloat() = default;
    /*! \brief Set all elements to a
     * \param[in] a The value
     */
    SimdFloat(float a) : v(_mm256_set1_ps(a)) {}
    /*! \brief From AVX type
     * \param[in] a The AVX vector
     */
    explicit SimdFloat(__m256 a) : v(a) {}
};

//! Eight booleans, the result of comparing SimdFloats
class SimdFloatBool
{
public:
    //! The data, all bits set for true
    __m256 v;
    /*! \brief From AVX type
     * \param[in] a The AVX vector
     */
    explicit SimdFloatBool(__m256 a) : v(a) {}
};

//! Load eight floats from memory
static inline SimdFloat load(const float *p) { return SimdFloat(_mm256_loadu_ps(p)); }

//! Store eight floats to memory
static inline void store(float *p, SimdFloat a) { _mm256_storeu_ps(p, a.v); }

/*! \brief Convert four 64-bit integers to doubles, rounded once
 * AVX2 has no conversion of 64-bit integers. The upper and lower 32 bits
 * are put in the mantissas of doubles with exponents of 2^84 and 2^52,
 * the offsets are subtracted and the parts added, which is exact up to
 * the rounding of the sum.
 * \param[in] v The integers
 * \return the doubles
 */
static inline __m256d int64ToDouble(__m256i v)
{
    const __m256i magicLo  = _mm256_set1_epi64x(0x4330000000000000LL); // 2^52
    const __m256i magicHi  = _mm256_set1_epi64x(0x4530000080000000LL); // 2^84 + 2^63
    const __m256d magicAll = _mm256_set1_pd(19342822341709703277445120.0); // 2^84 + 2^63 + 2^52
    __m256i       lo       = _mm256_blend_epi32(magicLo, v, 0x55);
    __m256i       hi       = _mm256_xor_si256(_mm256_srli_epi64(v, 32), magicHi);
    __m256d       hiD      = _mm256_sub_pd(_mm256_castsi256_pd(hi), magicAll);
    return _mm256_add_pd(hiD, _mm256_castsi256_pd(lo));
}

/*! \brief The differences of two times four integers, as doubles
 * \param[in] a The first integers
 * \param[in] b The second integers
 * \return a - b, computed with wrap-around in 64 bits
 */
static inline SimdDouble integerDifferenceDouble(const std::int64_t *a, const std::int64_t *b)
{
    __m256i d = _mm256_sub_epi64(_mm256_loadu_si256(reinterpret_cast<const __m256i *>(a)),
                                 _mm256_loadu_si256(reinterpret_cast<const __m256i *>(b)));
    return SimdDouble(int64ToDouble(d));
}

/*! \brief The differences of two times eight integers, as floats
 * Converted to double first, then rounded once to float.
 * \param[in] a The first integers
 * \param[in] b The second integers
 * \return a - b, computed with wrap-around in 64 bits
 */
static inline SimdFloat integerDifferenceFloat(const std::int64_t *a, const std::int64_t *b)
{
    __m128 lo = _mm256_cvtpd_ps(integerDifferenceDouble(a, b).v);
    __m128 hi = _mm256_cvtpd_ps(integerDifferenceDouble(a + 4, b + 4).v);
    return SimdFloat(_mm256_insertf128_ps(_mm256_castps128_ps256(lo), hi, 1));
}

/*! \brief Add eight floats to eight doubles in memory
 * \param[inout] p The doubles, two SimdDouble
 * \param[in]    a The floats
 */
static inline void addToDouble(double *p, SimdFloat a)
{
    _mm256_storeu_pd(p, _mm256_add_pd(_mm256_loadu_pd(p), _mm256_cvtps_pd(_mm256_castps256_ps128(a.v))));
    _mm256_storeu_pd(p + 4, _mm256_add_pd(_mm256_loadu_pd(p + 4), _mm256_cvtps_pd(_mm256_extractf128_ps(a.v, 1))));
}

//! \return a + b, element-wise
static inline SimdFloat operator+(SimdFloat a, SimdFloat b) { return SimdFloat(_mm256_add_ps(a.v, b.v)); }
//! \return a - b, element-wise
static inline SimdFloat operator-(SimdFloat a, SimdFloat b) { return SimdFloat(_mm256_sub_ps(a.v, b.v)); }
//! \return a * b, element-wise
static inline SimdFloat operator*(SimdFloat a, SimdFloat b) { return SimdFloat(_mm256_mul_ps(a.v, b.v)); }
//! \return a / b, element-wise
static inline SimdFloat operator/(SimdFloat a, SimdFloat b) { return SimdFloat(_mm256_div_ps(a.v, b.v)); }
//! \return -a, element-wise
static inline SimdFloat operator-(SimdFloat a) { return SimdFloat(_mm256_xor_ps(a.v, _mm256_set1_ps(-0.0f))); }
//! Add b to a element-wise, \return a
static inline SimdFloat &operator+=(SimdFloat &a, SimdFloat b) { a = a + b; return a; }
//! Subtract b from a element-wise, \return a
static inline SimdFloat &operator-=(SimdFloat &a, SimdFloat b) { a = a - b; return a; }
//! Multiply a by b element-wise, \return a
static inline SimdFloat &operator*=(SimdFloat &a, SimdFloat b) { a = a * b; return a; }

//! \return a < b, element-wise
static inline SimdFloatBool operator<(SimdFloat a, SimdFloat b) { return SimdFloatBool(_mm256_cmp_ps(a.v, b.v, _CMP_LT_OQ)); }
//! \return a > b, element-wise
static inline SimdFloatBool operator>(SimdFloat a, SimdFloat b) { return SimdFloatBool(_mm256_cmp_ps(a.v, b.v, _CMP_GT_OQ)); }
//! \return Logical and of a and b, element-wise
static inline SimdFloatBool operator&&(SimdFloatBool a, SimdFloatBool b) { return SimdFloatBool(_mm256_and_ps(a.v, b.v)); }
//! \return Logical not of a, element-wise
static inline SimdFloatBool operator!(SimdFloatBool a)
{
    return SimdFloatBool(_mm256_xor_ps(a.v, _mm256_castsi256_ps(_mm256_set1_epi32(-1))));
}

//! \return a*b + c
static inline SimdFloat fma(SimdFloat a, SimdFloat b, SimdFloat c) { return SimdFloat(_mm256_fmadd_ps(a.v, b.v, c.v)); }

//! \return a where m is true, b otherwise
static inline SimdFloat select(SimdFloatBool m, SimdFloat a, SimdFloat b) { return SimdFloat(_mm256_blendv_ps(b.v, a.v, m.v)); }

//! \return Element-wise minimum of a and b
static inline SimdFloat min(SimdFloat a, SimdFloat b) { return SimdFloat(_mm256_min_ps(a.v, b.v)); }
//! \return Element-wise maximum of a and b
static inline SimdFloat max(SimdFloat a, SimdFloat b) { return SimdFloat(_mm256_max_ps(a.v, b.v)); }
//! \return Element-wise absolute value of a
static inline SimdFloat abs(SimdFloat a) { return SimdFloat(_mm256_andnot_ps(_mm256_set1_ps(-0.0f), a.v)); }
//! \return Element-wise a rounded down to an integer value
static inline SimdFloat floor(SimdFloat a) { return SimdFloat(_mm256_floor_ps(a.v)); }
//! \return Element-wise square root of a
static inline SimdFloat sqrt(SimdFloat a) { return SimdFloat(_mm256_sqrt_ps(a.v)); }

/*! \brief Power of two
 * \param[in] n Integer values from -126 to 127
 * \return 2^n, made by putting n in the exponent bits
 */
static inline SimdFloat pow2(SimdFloat n)
{
    __m256i bits = _mm256_slli_epi32(_mm256_add_epi32(_mm256_cvtps_epi32(n.v), _mm256_set1_epi32(127)), 23);
    return SimdFloat(_mm256_castsi256_ps(bits));
}

//! \copydoc frexp(SimdDouble, SimdDouble *)
static inline SimdFloat frexp(SimdFloat a, SimdFloat *e)
{
    const __m256i bits = _mm256_castps_si256(a.v);
    *e = SimdFloat(_mm256_sub_ps(_mm256_cvtepi32_ps(_mm256_srli_epi32(bits, 23)), _mm256_set1_ps(126.0f)));
    const __m256i m = _mm256_or_si256(_mm256_and_si256(bits, _mm256_set1_epi32(0x007fffff)),
                                      _mm256_set1_epi32(0x3f000000));
    return SimdFloat(_mm256_castsi256_ps(m));
}

} // namespace simd

} // namespace alexandria

#endif
