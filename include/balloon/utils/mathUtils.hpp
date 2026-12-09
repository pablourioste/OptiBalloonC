#ifndef MATH_UTILS_HPP
#define MATH_UTILS_HPP

#include <cmath>
#include "balloon/utils/geoUtils.hpp"

namespace OB { 
    
    struct Vec3 {
        union {
            struct { double x, y, z; };
            struct { double north, east, down; };
        };

        Vec3() : x(0), y(0), z(0) {}
        Vec3(double _x, double _y, double _z) : x(_x), y(_y), z(_z) {}

        
        Vec3 operator+(const Vec3& v) const { return {x + v.x, y + v.y, z + v.z}; }
        Vec3 operator-(const Vec3& v) const { return {x - v.x, y - v.y, z - v.z}; }
        Vec3 operator*(double scalar) const { return {x * scalar, y * scalar, z * scalar}; }
        Vec3 operator/(double scalar) const { return {x / scalar, y / scalar, z / scalar}; }

        
        double norm() const { return std::sqrt(x*x + y*y + z*z); }
        double norm2D() const { return std::sqrt(x*x + y*y); }
        double dot(const Vec3& v) const { return x * v.x + y * v.y + z * v.z; }
        double dot2D(const Vec3& v) const { return x * v.x + y * v.y; }
   
        // Coonstructor accepts NED format and translates it to x,y,z frame.
        Vec3(const LocalNED& ned) 
            : x(ned.north), y(ned.east), z(ned.down) {}
        
    
    };

    inline Vec3 operator*(double scalar, const Vec3& v) { return v * scalar; }

    
    inline double cmod(double x, double y) {
        return x - y * std::floor(x / y);
    }



    struct Attitude  {double phi,theta,psi;};

}

#endif