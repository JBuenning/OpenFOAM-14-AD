/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2026 OpenFOAM-14-AD
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Typedef
    Foam::adScalar

Description
    Active (algorithmically differentiated) scalar: codi::RealReverse from
    CoDiPack.  This is the type of Foam::scalar in the AD build.

    doubleScalar remains a plain, passive double with the full set of scalar
    functions and IO, and should be used wherever no derivatives are needed.
    The passive value of any (active or passive) scalar is obtained with
    passiveValue().

SourceFiles
    adScalar.C

\*---------------------------------------------------------------------------*/

#ifndef adScalar_H
#define adScalar_H

#include "doubleScalar.H"
#include "floatScalar.H"

#include <codi.hpp>

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

typedef codi::RealReverse adScalar;


// * * * * * * * * * * * * * * * Passive values  * * * * * * * * * * * * * * //

//- Return the passive value of an active scalar
inline doubleScalar passiveValue(const adScalar& s)
{
    return s.getValue();
}

//- Return the passive value of a CoDiPack expression
template<class Impl>
inline doubleScalar passiveValue
(
    const codi::ExpressionInterface<doubleScalar, Impl>& e
)
{
    return e.cast().getValue();
}

//- Is T an active scalar or a CoDiPack expression of active scalars?
template<class T>
using isAdExpression =
    std::is_base_of<codi::ExpressionInterface<doubleScalar, T>, T>;


//- Evaluate a CoDiPack expression into an adScalar. Any other argument is
//  forwarded unchanged. Useful where the type of an expression matters,
//  e.g. in conditional operators and auto return types.
template<class T>
inline adScalar eval
(
    const T& e,
    std::enable_if_t<isAdExpression<T>::value>* = nullptr
)
{
    return e;
}

template<class T>
inline T&& eval
(
    T&& x,
    std::enable_if_t<!isAdExpression<std::decay_t<T>>::value>* = nullptr
)
{
    return std::forward<T>(x);
}


//- Convert a scalar (or expression) to type T. Conversions to arithmetic
//  types (label etc.) go through the passive value and so are not
//  differentiated.
template<class T, class S>
inline T scalarCast(const S& s)
{
    if constexpr (std::is_arithmetic<T>::value)
    {
        return T(passiveValue(s));
    }
    else
    {
        return T(s);
    }
}


// * * * * * * * * * * * * * * * * Constants * * * * * * * * * * * * * * * * //

// Largest and smallest scalar values allowed in certain parts of the code.
static const adScalar adScalarVGreat = doubleScalarVGreat;
static const adScalar adScalarVSmall = doubleScalarVSmall;

static const adScalar adScalarSmall = doubleScalarSmall;
static const adScalar adScalarGreat = doubleScalarGreat;

static const adScalar adScalarRootVGreat = doubleScalarRootVGreat;
static const adScalar adScalarRootVSmall = doubleScalarRootVSmall;

static const adScalar adScalarRootGreat = doubleScalarRootGreat;
static const adScalar adScalarRootSmall = doubleScalarRootSmall;

static const adScalar adScalarNaN = doubleScalarNaN;


//- Read whole of buf as a scalar. Return true if successful.
inline bool readScalar(const char* buf, adScalar& s)
{
    doubleScalar d;
    const bool ok = readScalar(buf, d);
    s = d;
    return ok;
}


// * * * * * * * * * * Functions with hand-coded derivatives * * * * * * * * //

namespace adScalarFunctions
{
    //- Return f(x) with the hand-computed derivative dfdx recorded on the tape
    inline adScalar unaryFunction
    (
        const adScalar& x,
        const doubleScalar f,
        const doubleScalar dfdx
    )
    {
        adScalar r(f);

        adScalar::Tape& tape = adScalar::getTape();

        if (tape.isActive() && tape.isIdentifierActive(x.getIdentifier()))
        {
            tape.storeManual(f, r.getIdentifier(), 1);
            tape.pushJacobianManual(dfdx, x.getValue(), x.getIdentifier());
        }

        return r;
    }

    //- Digamma function, derivative of lgamma
    inline doubleScalar digamma(doubleScalar x)
    {
        static const doubleScalar pi = 3.14159265358979323846;

        doubleScalar r = 0;

        // Reflection for negative arguments
        if (x <= 0)
        {
            return digamma(1 - x) - pi/::tan(pi*x);
        }

        // Recurrence to shift the argument into the asymptotic range
        while (x < 6)
        {
            r -= 1/x;
            x += 1;
        }

        // Asymptotic expansion
        const doubleScalar f = 1/(x*x);
        r +=
            ::log(x) - 0.5/x
          - f*(1.0/12 - f*(1.0/120 - f*(1.0/252 - f*(1.0/240 - f/132))));

        return r;
    }

    // Functions provided by CoDiPack
    using codi::sqrt;
    using codi::cbrt;
    using codi::exp;
    using codi::log;
    using codi::log10;
    using codi::sin;
    using codi::cos;
    using codi::tan;
    using codi::asin;
    using codi::acos;
    using codi::atan;
    using codi::sinh;
    using codi::cosh;
    using codi::tanh;
    using codi::asinh;
    using codi::acosh;
    using codi::atanh;
    using codi::erf;
    using codi::erfc;
    using codi::tgamma;

    // Functions not provided by CoDiPack

    inline adScalar lgamma(const adScalar& x)
    {
        const doubleScalar v = x.getValue();
        return unaryFunction(x, ::lgamma(v), digamma(v));
    }

    inline adScalar j0(const adScalar& x)
    {
        const doubleScalar v = x.getValue();
        return unaryFunction(x, ::j0(v), -::j1(v));
    }

    inline adScalar j1(const adScalar& x)
    {
        const doubleScalar v = x.getValue();
        return unaryFunction(x, ::j1(v), 0.5*(::j0(v) - ::jn(2, v)));
    }

    inline adScalar y0(const adScalar& x)
    {
        const doubleScalar v = x.getValue();
        return unaryFunction(x, ::y0(v), -::y1(v));
    }

    inline adScalar y1(const adScalar& x)
    {
        const doubleScalar v = x.getValue();
        return unaryFunction(x, ::y1(v), 0.5*(::y0(v) - ::yn(2, v)));
    }

    inline adScalar jn(const int n, const adScalar& x)
    {
        const doubleScalar v = x.getValue();
        const doubleScalar dfdx =
            n == 0 ? -::j1(v) : 0.5*(::jn(n - 1, v) - ::jn(n + 1, v));
        return unaryFunction(x, ::jn(n, v), dfdx);
    }

    inline adScalar yn(const int n, const adScalar& x)
    {
        const doubleScalar v = x.getValue();
        const doubleScalar dfdx =
            n == 0 ? -::y1(v) : 0.5*(::yn(n - 1, v) - ::yn(n + 1, v));
        return unaryFunction(x, ::yn(n, v), dfdx);
    }
}


// * * * * * * * * * * * * * Scalar.H instantiation  * * * * * * * * * * * * //

#define Scalar adScalar
#define ScalarVGreat adScalarVGreat
#define ScalarVSmall adScalarVSmall
#define ScalarRootVGreat adScalarRootVGreat
#define ScalarRootVSmall adScalarRootVSmall
#define ScalarNaN adScalarNaN
#define readScalar readAdScalar

inline Scalar mag(const Scalar& s)
{
    return codi::fabs(s);
}


// Binary functions max, min, pow, hypot and atan2 for any combination of
// active scalars, CoDiPack expressions and passive arithmetic values, at least
// one of them active. Being exact matches for all argument types, these are
// preferred over both CoDiPack's overloads (found by argument-dependent
// lookup) and the passive Foam overloads, so calls are never ambiguous.
// The result is evaluated to an adScalar, so it does not reference
// temporaries.

template<class A, class B>
using enableIfAdBinary = std::enable_if_t
<
    (isAdExpression<A>::value || isAdExpression<B>::value)
 && (isAdExpression<A>::value || std::is_arithmetic<A>::value)
 && (isAdExpression<B>::value || std::is_arithmetic<B>::value),
    adScalar
>;

namespace adScalarFunctions
{
    //- Pass active arguments by reference, convert passive ones to double
    template<class T>
    inline decltype(auto) passiveArg(const T& x)
    {
        if constexpr (std::is_arithmetic<T>::value)
        {
            return doubleScalar(x);
        }
        else
        {
            return (x);
        }
    }
}

#define AD_BINARY_FUNCTION(func)                                               \
template<class A, class B>                                                     \
inline enableIfAdBinary<A, B> func(const A& a, const B& b)                     \
{                                                                              \
    return codi::func                                                          \
    (                                                                          \
        adScalarFunctions::passiveArg(a),                                      \
        adScalarFunctions::passiveArg(b)                                       \
    );                                                                         \
}

AD_BINARY_FUNCTION(max)
AD_BINARY_FUNCTION(min)
AD_BINARY_FUNCTION(pow)
AD_BINARY_FUNCTION(hypot)
AD_BINARY_FUNCTION(atan2)

#undef AD_BINARY_FUNCTION


//- Non-deduced function parameter type (std::type_identity_t in C++20), e.g.
//  so that a null value -great or 0 does not take part in the deduction of
//  an active T from a list
template<class T>
struct nonDeducedType
{
    typedef T type;
};

template<class T>
using nonDeduced = typename nonDeducedType<T>::type;


// Binary functions of a non-scalar argument (e.g. a field or a dimensioned
// scalar) and a CoDiPack expression, e.g. max(field, 1 - x). The expression
// does not deduce to scalar, so it is evaluated to an adScalar and the call is
// forwarded to the overload for scalar (found by argument-dependent lookup on
// the other argument).

template<class T>
using isAdNonActiveExpression = std::integral_constant
<
    bool,
    isAdExpression<T>::value && !std::is_same<T, adScalar>::value
>;

//- Type to store the result of an expression of type T: scalar for CoDiPack
//  expressions, T otherwise
template<class T>
using evalType =
    std::conditional_t<isAdNonActiveExpression<T>::value, adScalar, T>;

template<class T>
using isAdNonScalar = std::integral_constant
<
    bool,
    !isAdExpression<T>::value && !std::is_arithmetic<T>::value
>;

#define AD_EXPRESSION_ARG_FUNCTION(func)                                       \
template                                                                       \
<                                                                              \
    class A,                                                                   \
    class E,                                                                   \
    std::enable_if_t                                                           \
    <                                                                          \
        isAdNonScalar<A>::value && isAdNonActiveExpression<E>::value,         \
        int                                                                    \
    > = 0                                                                      \
>                                                                              \
inline auto func(const A& a, const E& e)                                       \
 -> decltype(func(a, std::declval<const adScalar&>()))                         \
{                                                                              \
    return func(a, adScalar(e));                                               \
}                                                                              \
                                                                               \
template                                                                       \
<                                                                              \
    class E,                                                                   \
    class A,                                                                   \
    std::enable_if_t                                                           \
    <                                                                          \
        isAdNonScalar<A>::value && isAdNonActiveExpression<E>::value,         \
        int                                                                    \
    > = 0                                                                      \
>                                                                              \
inline auto func(const E& e, const A& a)                                       \
 -> decltype(func(std::declval<const adScalar&>(), a))                         \
{                                                                              \
    return func(adScalar(e), a);                                               \
}

AD_EXPRESSION_ARG_FUNCTION(max)
AD_EXPRESSION_ARG_FUNCTION(min)
AD_EXPRESSION_ARG_FUNCTION(pow)
AD_EXPRESSION_ARG_FUNCTION(hypot)
AD_EXPRESSION_ARG_FUNCTION(atan2)

#undef AD_EXPRESSION_ARG_FUNCTION


// Compound assignment of active scalars to integers, e.g. label *= scalar in
// generic code instantiated for label. As for double, the result is
// truncated; integers carry no derivatives.

#define AD_INTEGER_COMPOUND_ASSIGNMENT(op)                                     \
template                                                                       \
<                                                                              \
    class I,                                                                   \
    class T,                                                                   \
    std::enable_if_t                                                           \
    <                                                                          \
        std::is_integral<I>::value && isAdExpression<T>::value,               \
        int                                                                    \
    > = 0                                                                      \
>                                                                              \
inline I& operator op(I& i, const T& s)                                        \
{                                                                              \
    i op passiveValue(s);                                                      \
    return i;                                                                  \
}

AD_INTEGER_COMPOUND_ASSIGNMENT(+=)
AD_INTEGER_COMPOUND_ASSIGNMENT(-=)
AD_INTEGER_COMPOUND_ASSIGNMENT(*=)
AD_INTEGER_COMPOUND_ASSIGNMENT(/=)

#undef AD_INTEGER_COMPOUND_ASSIGNMENT


// Transcendental functions.  The call is qualified to avoid infinite
// recursion through argument-dependent lookup of Foam::func.
#define transFunc(func)                                                        \
inline Scalar func(const Scalar& s)                                            \
{                                                                              \
    return adScalarFunctions::func(s);                                         \
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#include "Scalar.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

//- Primitive traits for CoDiPack expressions (the results of arithmetic on
//  active scalars): they are rank-0 scalars with component type adScalar.
//  This lets expressions be passed directly to the templated scalar-argument
//  operators of VectorSpace etc. (EnableRank0).
template<template<typename> class Operation, class... Args>
class pTraits<codi::ComputeExpression<doubleScalar, Operation, Args...>>
:
    public pTraits<Scalar>
{
public:

    using pTraits<Scalar>::pTraits;
};


// Expressions may also be deduced as their CoDiPack base class
template<class Impl>
class pTraits<codi::ExpressionInterface<doubleScalar, Impl>>
:
    public pTraits<Scalar>
{
public:

    using pTraits<Scalar>::pTraits;
};



inline Scalar jn(const int n, const Scalar& s)
{
    return adScalarFunctions::jn(n, s);
}

inline Scalar yn(const int n, const Scalar& s)
{
    return adScalarFunctions::yn(n, s);
}

#undef Scalar
#undef ScalarVGreat
#undef ScalarVSmall
#undef ScalarRootVGreat
#undef ScalarRootVSmall
#undef ScalarNaN
#undef readScalar
#undef transFunc


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
