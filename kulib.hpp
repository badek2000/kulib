#ifndef KULIB_HPP_
#define KULIB_HPP_

#include <ostream> // TODO: Include ostream macro
#include <type_traits>
#include <cassert>
#include <cmath>

namespace kulib {

template<typename T>
class quaternion {
    static_assert(std::is_arithmetic_v<T>, "quaternion<T> T must be arithmetic");

public:
    quaternion() noexcept = default;
    constexpr quaternion(T _w, T _i, T _j, T _k) noexcept : w{_w}, i{_i}, j{_j}, k{_k} {}

    [[nodiscard]] constexpr quaternion conjugate() const noexcept { return {w, -i, -j, -k}; }
    [[nodiscard]] constexpr T norm2() const noexcept { return w*w + i*i + j*j + k*k; }

    [[nodiscard]] constexpr T norm() const noexcept {
        return std::sqrt(norm2());
    }

    [[nodiscard]] constexpr quaternion inverse() const {
        const T n2 = norm2();
        assert((n2 != T{}) && "inverse() of zero quaternion");
        return conjugate() / n2;
    }

    constexpr quaternion& normalize() {
        T n = norm();
        assert((n > T{}) && "Cannot normalize zero quaternion");
        return (*this) /= n;
    }

    constexpr quaternion& operator+=(const quaternion& b) noexcept {
        w += b.w; i += b.i; j += b.j; k += b.k;
        return *this;
    }

    constexpr quaternion& operator-=(const quaternion& b) noexcept {
        w -= b.w; i -= b.i; j -= b.j; k -= b.k;
        return *this;
    }

    // Hamilton product
    constexpr quaternion& operator*=(const quaternion& b) noexcept {
        const T aw = w, ai = i, aj = j, ak = k;

        w = aw*b.w - ai*b.i - aj*b.j - ak*b.k;
        i = aw*b.i + ai*b.w + aj*b.k - ak*b.j;
        j = aw*b.j - ai*b.k + aj*b.w + ak*b.i;
        k = aw*b.k + ai*b.j - aj*b.i + ak*b.w;

        return *this;
    }

    constexpr quaternion& operator*=(T s) noexcept {
        w *= s; i *= s; j *= s; k *= s;
        return *this;
    }

    constexpr quaternion& operator/=(T s) {
        assert(s != T{} && "divide by zero scalar");
        w /= s; i /= s; j /= s; k /= s;
        return *this;
    }

    constexpr quaternion& operator/=(const quaternion& b) {
        return (*this) *= b.inverse();
    }

    friend constexpr quaternion operator+(quaternion a, const quaternion& b) noexcept { return a += b; }
    friend constexpr quaternion operator-(quaternion a, const quaternion& b) noexcept { return a -= b; }

    friend constexpr quaternion operator*(quaternion a, T s) noexcept { return a *= s; }
    friend constexpr quaternion operator*(T s, quaternion a) noexcept { return a *= s; }
    friend constexpr quaternion operator*(quaternion a, const quaternion& b) noexcept { return a *= b; }

    friend constexpr quaternion operator/(quaternion a, T s) { return a /= s; }
    friend constexpr quaternion operator/(quaternion a, const quaternion& b) { return a /= b; }

    friend constexpr bool operator==(const quaternion& a, const quaternion& b) {
        return (a.w == b.w) && (a.i == b.i) && (a.j == b.j) && (a.k == b.k);
    }
    friend constexpr bool operator!=(const quaternion& a, const quaternion& b) {
        return !(a == b);
    } 

    [[nodiscard]] constexpr T real() const noexcept { return w; }
    [[nodiscard]] constexpr T x() const noexcept { return i; }
    [[nodiscard]] constexpr T y() const noexcept { return j; }
    [[nodiscard]] constexpr T z() const noexcept { return k; }

    friend std::ostream& operator<<(std::ostream& os, const quaternion& b) {
        auto print_val = [&](T val, char axis) {
            if (val >= 0) os << "+";
            os << val << axis;
        };

        os << b.w;
        print_val(b.i, 'i');
        print_val(b.j, 'j');
        print_val(b.k, 'k');
        return os;
    }

private:
    T w{};
    T i{};
    T j{};
    T k{};
};

} // namespace kulib

#endif // KULIB_HPP_
