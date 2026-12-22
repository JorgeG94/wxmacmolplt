#include "HessianModes.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace mmp {

namespace {

/// sqrt(hartree / (amu bohr^2)) / (2 pi c), in cm^-1.
const double kWavenumberPerRootEigenvalue = 5140.4871;

/// A principal moment of inertia below this fraction of the largest is a
/// rotation that does not exist (a linear molecule). Coordinates printed to
/// 1e-6 give about 1e-12 for an exactly linear molecule; a bend of 0.1 degree
/// gives about 1e-6.
const double kLinearMomentRatio = 1.0e-6;

/* Householder reduction to tridiagonal form followed by the implicit QL
 * iteration (tred2 and tql2 of Bowdler, Martin, Reinsch and Wilkinson, as in
 * the public domain JAMA library). v holds the symmetric n x n matrix on entry
 * and the eigenvectors in its columns on return; d the eigenvalues, ascending.
 * v is stored column by column, which is how the loops below walk it.
 */
void Tridiagonalize(std::vector<double> & v, std::vector<double> & d, std::vector<double> & e,
					int n) {
	auto V = [&v, n](int i, int j) -> double & { return v[static_cast<std::size_t>(j) * n + i]; };
	for (int j = 0; j < n; j++) d[j] = V(n - 1, j);
	for (int i = n - 1; i > 0; i--) {
		double scale = 0.0, h = 0.0;
		for (int k = 0; k < i; k++) scale += std::fabs(d[k]);
		if (scale == 0.0) {
			e[i] = d[i - 1];
			for (int j = 0; j < i; j++) {
				d[j] = V(i - 1, j);
				V(i, j) = 0.0;
				V(j, i) = 0.0;
			}
		} else {
			for (int k = 0; k < i; k++) {
				d[k] /= scale;
				h += d[k] * d[k];
			}
			double f = d[i - 1];
			double g = f > 0 ? -std::sqrt(h) : std::sqrt(h);
			e[i] = scale * g;
			h -= f * g;
			d[i - 1] = f - g;
			for (int j = 0; j < i; j++) e[j] = 0.0;
			for (int j = 0; j < i; j++) {
				f = d[j];
				V(j, i) = f;
				g = e[j] + V(j, j) * f;
				for (int k = j + 1; k <= i - 1; k++) {
					g += V(k, j) * d[k];
					e[k] += V(k, j) * f;
				}
				e[j] = g;
			}
			f = 0.0;
			for (int j = 0; j < i; j++) {
				e[j] /= h;
				f += e[j] * d[j];
			}
			const double hh = f / (h + h);
			for (int j = 0; j < i; j++) e[j] -= hh * d[j];
			for (int j = 0; j < i; j++) {
				f = d[j];
				g = e[j];
				for (int k = j; k <= i - 1; k++) V(k, j) -= (f * e[k] + g * d[k]);
				d[j] = V(i - 1, j);
				V(i, j) = 0.0;
			}
		}
		d[i] = h;
	}
	for (int i = 0; i < n - 1; i++) {
		V(n - 1, i) = V(i, i);
		V(i, i) = 1.0;
		const double h = d[i + 1];
		if (h != 0.0) {
			for (int k = 0; k <= i; k++) d[k] = V(k, i + 1) / h;
			for (int j = 0; j <= i; j++) {
				double g = 0.0;
				for (int k = 0; k <= i; k++) g += V(k, i + 1) * V(k, j);
				for (int k = 0; k <= i; k++) V(k, j) -= g * d[k];
			}
		}
		for (int k = 0; k <= i; k++) V(k, i + 1) = 0.0;
	}
	for (int j = 0; j < n; j++) {
		d[j] = V(n - 1, j);
		V(n - 1, j) = 0.0;
	}
	V(n - 1, n - 1) = 1.0;
	e[0] = 0.0;
}

/// Eigenvalues (ascending) and eigenvectors of a symmetric matrix: eigenvector k
/// is returned in v[k * n] ... v[k * n + n - 1].
void SymmetricEigen(std::vector<double> & v, std::vector<double> & d, int n) {
	d.assign(static_cast<std::size_t>(n), 0.0);
	if (n == 0) return;
	std::vector<double> e(static_cast<std::size_t>(n), 0.0);
	Tridiagonalize(v, d, e, n);
	auto V = [&v, n](int i, int j) -> double & { return v[static_cast<std::size_t>(j) * n + i]; };
	for (int i = 1; i < n; i++) e[i - 1] = e[i];
	e[n - 1] = 0.0;
	double f = 0.0, tst1 = 0.0;
	const double eps = std::ldexp(1.0, -52);
	for (int l = 0; l < n; l++) {
		tst1 = std::max(tst1, std::fabs(d[l]) + std::fabs(e[l]));
		int m = l;
		while (m < n - 1 && std::fabs(e[m]) > eps * tst1) m++;
		int iterations = 0;
		while (m > l && std::fabs(e[l]) > eps * tst1) {
			if (++iterations > 200)
				throw std::invalid_argument("the Hessian could not be diagonalised");
			double g = d[l];
			double p = (d[l + 1] - g) / (2.0 * e[l]);
			double r = std::hypot(p, 1.0);
			if (p < 0) r = -r;
			d[l] = e[l] / (p + r);
			d[l + 1] = e[l] * (p + r);
			const double dl1 = d[l + 1];
			double h = g - d[l];
			for (int i = l + 2; i < n; i++) d[i] -= h;
			f += h;
			p = d[m];
			double c = 1.0, c2 = c, c3 = c, s = 0.0, s2 = 0.0;
			const double el1 = e[l + 1];
			for (int i = m - 1; i >= l; i--) {
				c3 = c2;
				c2 = c;
				s2 = s;
				g = c * e[i];
				h = c * p;
				r = std::hypot(p, e[i]);
				e[i + 1] = s * r;
				s = e[i] / r;
				c = p / r;
				p = c * d[i] - s * g;
				d[i + 1] = h + s * (c * g + s * d[i]);
				for (int k = 0; k < n; k++) {
					h = V(k, i + 1);
					V(k, i + 1) = s * V(k, i) + c * h;
					V(k, i) = c * V(k, i) - s * h;
				}
			}
			p = -s * s2 * c3 * el1 * e[l] / dl1;
			e[l] = s * p;
			d[l] = c * p;
		}
		d[l] += f;
		e[l] = 0.0;
	}
	for (int i = 0; i < n - 1; i++) {
		int k = i;
		for (int j = i + 1; j < n; j++)
			if (d[j] < d[k]) k = j;
		if (k != i) {
			std::swap(d[i], d[k]);
			for (int j = 0; j < n; j++) std::swap(V(j, i), V(j, k));
		}
	}
}

/// The mass-weighted, orthonormal translations and rotations.
std::vector<std::vector<double>> RigidMotions(const std::vector<double> & masses,
											  const std::vector<double> & coordinates) {
	const std::size_t n = masses.size();
	double total = 0.0, centre[3] = {0.0, 0.0, 0.0};
	for (std::size_t a = 0; a < n; a++) {
		total += masses[a];
		for (int c = 0; c < 3; c++) centre[c] += masses[a] * coordinates[3 * a + c];
	}
	for (int c = 0; c < 3; c++) centre[c] /= total;

	std::vector<double> inertia(9, 0.0);
	for (std::size_t a = 0; a < n; a++) {
		const double r[3] = {coordinates[3 * a] - centre[0], coordinates[3 * a + 1] - centre[1],
							 coordinates[3 * a + 2] - centre[2]};
		const double square = r[0] * r[0] + r[1] * r[1] + r[2] * r[2];
		for (int i = 0; i < 3; i++)
			for (int j = 0; j < 3; j++)
				inertia[3 * i + j] += masses[a] * ((i == j ? square : 0.0) - r[i] * r[j]);
	}
	std::vector<double> moments;
	SymmetricEigen(inertia, moments, 3);

	std::vector<std::vector<double>> motions;
	auto add = [&motions](std::vector<double> & v) {
		double norm = 0.0;
		for (double x : v) norm += x * x;
		norm = std::sqrt(norm);
		for (double & x : v) x /= norm;
		motions.push_back(v);
	};
	for (int c = 0; c < 3; c++) {
		std::vector<double> v(3 * n, 0.0);
		for (std::size_t a = 0; a < n; a++) v[3 * a + c] = std::sqrt(masses[a]);
		add(v);
	}
	// Rotations about the principal axes are orthogonal to each other and,
	// taken about the centre of mass, to the translations.
	for (int k = 0; k < 3; k++) {
		if (!(moments[2] > 0.0) || moments[k] <= kLinearMomentRatio * moments[2]) continue;
		const double axis[3] = {inertia[3 * k], inertia[3 * k + 1], inertia[3 * k + 2]};
		std::vector<double> v(3 * n, 0.0);
		for (std::size_t a = 0; a < n; a++) {
			const double r[3] = {coordinates[3 * a] - centre[0], coordinates[3 * a + 1] - centre[1],
								 coordinates[3 * a + 2] - centre[2]};
			const double w = std::sqrt(masses[a]);
			v[3 * a] = w * (axis[1] * r[2] - axis[2] * r[1]);
			v[3 * a + 1] = w * (axis[2] * r[0] - axis[0] * r[2]);
			v[3 * a + 2] = w * (axis[0] * r[1] - axis[1] * r[0]);
		}
		add(v);
	}
	return motions;
}

/// x -= 2 (w . x) w for a unit vector w, on the entries x[0], x[stride], ...
void Reflect(const std::vector<double> & w, double * x, std::size_t stride) {
	double dot = 0.0;
	for (std::size_t i = 0; i < w.size(); i++) dot += w[i] * x[i * stride];
	for (std::size_t i = 0; i < w.size(); i++) x[i * stride] -= 2.0 * dot * w[i];
}

} // namespace

NormalModes ModesFromHessian(const std::vector<double> & hessian,
							 const std::vector<double> & masses,
							 const std::vector<double> & coordinates) {
	const std::size_t natoms = masses.size();
	if (natoms > kMaxHessianModeAtoms)
		throw std::invalid_argument("too many atoms for normal modes");
	const std::size_t size = 3 * natoms;
	if (natoms == 0 || coordinates.size() != size || hessian.size() != size * size)
		throw std::invalid_argument("Hessian, masses and coordinates do not agree in size");
	for (double m : masses)
		if (!(m > 0.0) || !std::isfinite(m))
			throw std::invalid_argument("atomic mass is not positive");
	for (double x : coordinates)
		if (!std::isfinite(x)) throw std::invalid_argument("coordinate is not finite");
	for (double x : hessian)
		if (!std::isfinite(x)) throw std::invalid_argument("Hessian element is not finite");

	std::vector<double> weighted(size * size);
	for (std::size_t i = 0; i < size; i++)
		for (std::size_t j = 0; j < size; j++)
			weighted[i * size + j] = 0.5 * (hessian[i * size + j] + hessian[j * size + i]) /
									 std::sqrt(masses[i / 3] * masses[j / 3]);

	// Householder reflections that carry the rigid motions onto the first unit
	// vectors; the rest of the basis then spans the vibrations.
	std::vector<std::vector<double>> motions = RigidMotions(masses, coordinates);
	const std::size_t rigid = motions.size();
	std::vector<std::vector<double>> reflectors;
	for (std::size_t k = 0; k < rigid; k++) {
		std::vector<double> w = motions[k];
		for (const std::vector<double> & earlier : reflectors) Reflect(earlier, w.data(), 1);
		for (std::size_t i = 0; i < k; i++) w[i] = 0.0;
		double norm = 0.0;
		for (double x : w) norm += x * x;
		w[k] += std::copysign(std::sqrt(norm), w[k]);
		norm = 0.0;
		for (double x : w) norm += x * x;
		norm = std::sqrt(norm);
		for (double & x : w) x /= norm;
		reflectors.push_back(w);
	}
	for (const std::vector<double> & w : reflectors) {
		for (std::size_t j = 0; j < size; j++) Reflect(w, &weighted[j], size);
		for (std::size_t i = 0; i < size; i++) Reflect(w, &weighted[i * size], 1);
	}

	const std::size_t count = size - rigid;
	std::vector<double> block(count * count);
	for (std::size_t i = 0; i < count; i++)
		for (std::size_t j = 0; j < count; j++)
			block[i * count + j] = weighted[(i + rigid) * size + j + rigid];
	std::vector<double> values;
	SymmetricEigen(block, values, static_cast<int>(count));

	NormalModes result;
	result.wavenumbers.reserve(count);
	result.vectors.reserve(count * size);
	for (std::size_t mode = 0; mode < count; mode++) {
		std::vector<double> v(size, 0.0);
		for (std::size_t i = 0; i < count; i++) v[i + rigid] = block[mode * count + i];
		for (std::size_t k = reflectors.size(); k > 0; k--) Reflect(reflectors[k - 1], v.data(), 1);
		double largest = 0.0;
		for (double x : v) largest = std::max(largest, std::fabs(x));
		// Symmetry gives several components of equal size; take the first.
		for (double x : v) {
			if (std::fabs(x) < largest * (1.0 - 1.0e-4)) continue;
			if (x < 0.0)
				for (double & y : v) y = -y;
			break;
		}
		result.vectors.insert(result.vectors.end(), v.begin(), v.end());
		result.wavenumbers.push_back(std::copysign(
			kWavenumberPerRootEigenvalue * std::sqrt(std::fabs(values[mode])), values[mode]));
	}
	return result;
}

} // namespace mmp
