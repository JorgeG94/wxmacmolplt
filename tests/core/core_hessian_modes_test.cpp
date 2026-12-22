/*
 * ModesFromHessian on spring models whose frequencies and modes are known in
 * closed form.
 */

#include "HessianModes.h"

#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <vector>

namespace {

int failures = 0;

#define CHECK(condition)                                                                           \
	do {                                                                                           \
		if (!(condition)) {                                                                        \
			std::printf("FAIL  line %d: %s\n", __LINE__, #condition);                              \
			failures++;                                                                            \
		}                                                                                          \
	} while (false)

bool Near(double a, double b, double tolerance) { return std::fabs(a - b) <= tolerance; }

/// cm^-1 per sqrt(hartree / bohr^2 / amu).
const double kUnit = 5140.4871;

/// Adds the Hessian of a spring of constant k along the line between two atoms.
void AddSpring(std::vector<double> & hessian, const std::vector<double> & x, int a, int b,
			   double k) {
	const size_t size = x.size();
	double n[3], length = 0.0;
	for (int c = 0; c < 3; c++) {
		n[c] = x[3 * b + c] - x[3 * a + c];
		length += n[c] * n[c];
	}
	for (double & v : n) v /= std::sqrt(length);
	const int atoms[2] = {a, b};
	for (int p = 0; p < 2; p++)
		for (int q = 0; q < 2; q++)
			for (int i = 0; i < 3; i++)
				for (int j = 0; j < 3; j++)
					hessian[(3 * atoms[p] + i) * size + 3 * atoms[q] + j] +=
						(p == q ? k : -k) * n[i] * n[j];
}

void TestDiatomic() {
	const std::vector<double> x = {0.1, 0.2, 0.3, 0.6, 0.9, 1.0};
	const std::vector<double> mass = {1.0, 19.0};
	std::vector<double> hessian(36, 0.0);
	AddSpring(hessian, x, 0, 1, 0.5);
	// A force on the centre of mass is not a vibration and must not show up.
	for (int c = 0; c < 3; c++)
		for (int a = 0; a < 2; a++)
			for (int b = 0; b < 2; b++)
				hessian[(3 * a + c) * 6 + 3 * b + c] += 0.7 * mass[a] * mass[b] / 20.0;

	const mmp::NormalModes modes = mmp::ModesFromHessian(hessian, mass, x);
	CHECK(modes.wavenumbers.size() == 1);
	CHECK(modes.vectors.size() == 6);
	if (modes.wavenumbers.size() != 1) return;
	const double reduced = 1.0 * 19.0 / 20.0;
	CHECK(Near(modes.wavenumbers[0], kUnit * std::sqrt(0.5 / reduced), 0.01));
	// Mass-weighted: the two atoms carry sqrt(mu/m) along the bond, opposed.
	double n[3] = {0.5, 0.7, 0.7};
	const double length = std::sqrt(0.25 + 0.49 + 0.49);
	for (int c = 0; c < 3; c++) {
		CHECK(Near(modes.vectors[c], std::sqrt(reduced / 1.0) * n[c] / length, 1e-9));
		CHECK(Near(modes.vectors[3 + c], -std::sqrt(reduced / 19.0) * n[c] / length, 1e-9));
	}
}

/// O=C=O with two stretching springs and no bending: two bends of zero, the
/// symmetric stretch k/mO and the antisymmetric k (1/mO + 2/mC).
void TestLinearTriatomic() {
	const std::vector<double> x = {0.0, 0.0, -1.16, 0.0, 0.0, 0.0, 0.0, 0.0, 1.16};
	const std::vector<double> mass = {16.0, 12.0, 16.0};
	std::vector<double> hessian(81, 0.0);
	AddSpring(hessian, x, 0, 1, 1.0);
	AddSpring(hessian, x, 1, 2, 1.0);
	const mmp::NormalModes modes = mmp::ModesFromHessian(hessian, mass, x);
	CHECK(modes.wavenumbers.size() == 4);
	if (modes.wavenumbers.size() != 4) return;
	CHECK(Near(modes.wavenumbers[0], 0.0, 0.01));
	CHECK(Near(modes.wavenumbers[1], 0.0, 0.01));
	CHECK(Near(modes.wavenumbers[2], kUnit * std::sqrt(1.0 / 16.0), 0.01));
	CHECK(Near(modes.wavenumbers[3], kUnit * std::sqrt(1.0 / 16.0 + 2.0 / 12.0), 0.01));
	// Symmetric stretch: the carbon stands still, the oxygens oppose.
	const double * symmetric = &modes.vectors[2 * 9];
	CHECK(Near(symmetric[2], std::sqrt(0.5), 1e-9));
	CHECK(Near(symmetric[5], 0.0, 1e-9));
	CHECK(Near(symmetric[8], -std::sqrt(0.5), 1e-9));
}

/// Three springs on a bent molecule: 3 vibrations, unit length, no net
/// momentum; a negative spring constant gives a negative wavenumber.
void TestBentAndImaginary() {
	const std::vector<double> x = {0.0, 0.0, 0.2, 0.0, 1.4, -0.9, 0.0, -1.4, -0.9};
	const std::vector<double> mass = {16.0, 1.0, 1.0};
	std::vector<double> hessian(81, 0.0);
	AddSpring(hessian, x, 0, 1, 0.5);
	AddSpring(hessian, x, 0, 2, 0.5);
	AddSpring(hessian, x, 1, 2, -0.05);
	const mmp::NormalModes modes = mmp::ModesFromHessian(hessian, mass, x);
	CHECK(modes.wavenumbers.size() == 3);
	if (modes.wavenumbers.size() != 3) return;
	CHECK(modes.wavenumbers[0] < -100.0);
	CHECK(modes.wavenumbers[1] > 1000.0);
	CHECK(modes.wavenumbers[2] > modes.wavenumbers[1]);
	for (int m = 0; m < 3; m++) {
		const double * v = &modes.vectors[m * 9];
		double norm = 0.0;
		for (int i = 0; i < 9; i++) norm += v[i] * v[i];
		CHECK(Near(norm, 1.0, 1e-9));
		for (int c = 0; c < 3; c++) {
			double momentum = 0.0;
			for (int a = 0; a < 3; a++) momentum += std::sqrt(mass[a]) * v[3 * a + c];
			CHECK(Near(momentum, 0.0, 1e-9));
		}
		// The vector is an eigenvector of the mass-weighted Hessian, with the
		// eigenvalue its wavenumber states.
		const double value =
			std::copysign(std::pow(modes.wavenumbers[m] / kUnit, 2), modes.wavenumbers[m]);
		for (int i = 0; i < 9; i++) {
			double product = 0.0;
			for (int j = 0; j < 9; j++)
				product += hessian[i * 9 + j] / std::sqrt(mass[i / 3] * mass[j / 3]) * v[j];
			CHECK(Near(product, value * v[i], 1e-9));
		}
	}
}

bool Throws(const std::vector<double> & hessian, const std::vector<double> & mass,
			const std::vector<double> & x) {
	try {
		mmp::ModesFromHessian(hessian, mass, x);
	} catch (const std::invalid_argument &) {
		return true;
	}
	return false;
}

void TestEdges() {
	CHECK(mmp::ModesFromHessian(std::vector<double>(9, 1.0), {4.0}, {1.0, 2.0, 3.0})
			  .wavenumbers.empty());
	CHECK(Throws(std::vector<double>(8, 0.0), {1.0}, {0.0, 0.0, 0.0}));
	CHECK(Throws(std::vector<double>(9, 0.0), {0.0}, {0.0, 0.0, 0.0}));
	CHECK(Throws(std::vector<double>(9, std::nan("")), {1.0}, {0.0, 0.0, 0.0}));
	CHECK(Throws({}, {}, {}));
}

} // namespace

int main() {
	TestDiatomic();
	TestLinearTriatomic();
	TestBentAndImaginary();
	TestEdges();
	std::printf("%d failures\n", failures);
	return failures ? 1 : 0;
}
