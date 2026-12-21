#pragma once
#include <cmath>
#include <cstring>

// Column-major 4x4 matrices, WebGPU clip space (z in 0..1), right-handed view
// space looking down -z.
struct Mat4 {
	float m[16];
	static Mat4 identity() { Mat4 r{}; r.m[0] = r.m[5] = r.m[10] = r.m[15] = 1; return r; }
};
inline Mat4 operator*(const Mat4 &a, const Mat4 &b) {
	Mat4 r{};
	for (int c = 0; c < 4; ++c)
		for (int row = 0; row < 4; ++row) {
			float s = 0;
			for (int k = 0; k < 4; ++k) s += a.m[k * 4 + row] * b.m[c * 4 + k];
			r.m[c * 4 + row] = s;
		}
	return r;
}
inline Mat4 perspective(float fovy, float aspect, float zn, float zf) {
	Mat4 r{};
	float f = 1.0f / std::tan(fovy * 0.5f);
	r.m[0] = f / aspect;
	r.m[5] = f;
	r.m[10] = zf / (zn - zf);
	r.m[11] = -1;
	r.m[14] = zn * zf / (zn - zf);
	return r;
}
inline Mat4 translate(float x, float y, float z) { Mat4 r = Mat4::identity(); r.m[12] = x; r.m[13] = y; r.m[14] = z; return r; }
inline Mat4 rotateX(float a) { Mat4 r = Mat4::identity(); float c = std::cos(a), s = std::sin(a); r.m[5] = c; r.m[6] = s; r.m[9] = -s; r.m[10] = c; return r; }
inline Mat4 rotateY(float a) { Mat4 r = Mat4::identity(); float c = std::cos(a), s = std::sin(a); r.m[0] = c; r.m[2] = -s; r.m[8] = s; r.m[10] = c; return r; }
