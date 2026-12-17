#ifndef SIMUCELL2D_VEC2_HPP
#define SIMUCELL2D_VEC2_HPP

#include <cmath>

namespace sc2d
{
    // Plane vector. Lengths in m, forces in N per metre of depth.
    struct vec2
    {
        double x = 0.0, y = 0.0;

        vec2() = default;
        vec2(const double x_, const double y_) : x(x_), y(y_) {}

        vec2 operator+(const vec2 &o) const noexcept { return {x + o.x, y + o.y}; }
        vec2 operator-(const vec2 &o) const noexcept { return {x - o.x, y - o.y}; }
        vec2 operator*(const double s) const noexcept { return {x * s, y * s}; }
        vec2 operator/(const double s) const noexcept { return {x / s, y / s}; }
        vec2 &operator+=(const vec2 &o) noexcept { x += o.x; y += o.y; return *this; }
        vec2 &operator-=(const vec2 &o) noexcept { x -= o.x; y -= o.y; return *this; }
        vec2 operator-() const noexcept { return {-x, -y}; }

        double dot(const vec2 &o) const noexcept { return x * o.x + y * o.y; }
        double cross(const vec2 &o) const noexcept { return x * o.y - y * o.x; }
        double squared_norm() const noexcept { return x * x + y * y; }
        double norm() const noexcept { return std::sqrt(x * x + y * y); }
        vec2 normalized() const noexcept { const double n = norm(); return n > 0.0 ? vec2(x / n, y / n) : vec2(0.0, 0.0); }

        // Turned a quarter turn clockwise. Used to get an edge normal from its tangent.
        vec2 perp() const noexcept { return {y, -x}; }

        void reset() noexcept { x = 0.0; y = 0.0; }
        bool is_finite() const noexcept { return std::isfinite(x) && std::isfinite(y); }
    };
}

#endif
