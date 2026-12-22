#include <iomanip>
#include <iostream>
#include <map>
#include <vector>
#include <sstream>

#include "Geometries.h"
#include "Globals.h"
#include "Math3D.h"
#include <algorithm>

typedef std::map<std::string, int, std::less<std::string> > vidx_map_t;

void IssueVertexOcta(float *verts,
                     vidx_map_t& vidx_map,
                     const CPoint3D& v);
void IssueTriangleOcta(float *verts,
                       vidx_map_t& vidx_map,
                       int *faces,
                       int level,
					   int& nfaces_so_far,
                       const CPoint3D& v0,
                       const CPoint3D& v1,
                       const CPoint3D& v2);

// --------------------------------------------------------------------------- 

Matrix2D::Matrix2D() {
	data = NULL;
	Init(0, 0, NULL);
}

// --------------------------------------------------------------------------- 

Matrix2D::Matrix2D(const Matrix2D& src) {
	data = NULL;
	Init(src.nrows, src.ncols, src.data);
}

// --------------------------------------------------------------------------- 

Matrix2D::Matrix2D(const int nrows, const int ncols) {
	data = NULL;
	Init(nrows, ncols, NULL);
}

// --------------------------------------------------------------------------- 

Matrix2D::Matrix2D(const int nrows, const int ncols, const float *data) {
	this->data = NULL;
	Init(nrows, ncols, data);
}

// --------------------------------------------------------------------------- 

void Matrix2D::Init(const int inrows, const int incols, const float *indata) {

	nrows = inrows;
	ncols = incols;

	if (data) {
		delete[] data;
	}

	data = new float[nrows * ncols];

	if (indata) {
		memcpy(data, indata, sizeof(float) * nrows * ncols);
	}
}

// --------------------------------------------------------------------------- 

Matrix2D::~Matrix2D() {
	delete[] data;
	data = NULL;
}

// --------------------------------------------------------------------------- 

Matrix2D Matrix2D::Transpose(void) const {

	int i, j;
	Matrix2D new_matrix = Matrix2D(ncols, nrows);

	for (i = 0; i < nrows; i++) {
		for (j = 0; j < ncols; j++) {
			new_matrix.data[j * nrows + i] = data[i * ncols + j];
		}
	}

	return new_matrix;

}

// --------------------------------------------------------------------------- 

Matrix2D Matrix2D::operator*=(float x) {
	for (int i = 0; i < nrows * ncols; i++) {
		data[i] *= x;
	}
	return *this;
}

// --------------------------------------------------------------------------- 

const Matrix2D& Matrix2D::operator=(const Matrix2D& m) {
	
	if (this != &m) {
		Init(m.nrows, m.ncols, m.data);
	}

	return *this;

}

// --------------------------------------------------------------------------- 

const Matrix2D& Matrix2D::operator=(float x) {
	
	for (int i = 0; i < nrows * ncols; i++) {
		data[i] = x;
	}

	return *this;

}

// --------------------------------------------------------------------------- 

std::ostream& operator<<(std::ostream& stream, const Matrix2D& m) {
	
	int r, c;

	stream << std::fixed << std::showpoint << std::setprecision(4);
	for (r = 0; r < m.nrows; r++) {
		for (c = 0; c < m.ncols; c++) {
			stream << std::setw(10) << m.data[c + r * m.ncols] << " ";
		}
		stream << std::endl;
	}

	return stream;
}

// ------------------------------------------------------------------------

Matrix2D Matrix2D::operator*(const Matrix2D& b) const {

	Matrix2D new_m;
  	int i, j, k;
  	int c_i;

	new_m = Matrix2D(this->nrows, b.ncols);

  	for (i = 0; i < this->nrows; i++) {
  		for (j = 0; j < b.ncols; j++) {
  			c_i = i * b.ncols + j;
  			new_m.data[c_i] = 0;
  			for (k = 0; k < this->ncols; k++) {
  				new_m.data[c_i] += this->data[i * this->ncols + k] *
					               b.data[k * b.ncols + j];
  			}
  		}
  	}

	return new_m;

}

// --------------------------------------------------------------------------- 

// Numerical Recipes helpers for SVD (all float, as the macros they replace).
static inline float NR_SIGN(float a, float b) {
   return b >= 0.0f ? fabs(a) : -fabs(a);
}

static inline float PYTHAG(float a, float b) {
   const float at = fabs(a);
   const float bt = fabs(b);
   if (at > bt) {
      const float ct = bt / at;
      return at * sqrtf(1.0f + ct * ct);
   }
   if (bt) {
      const float ct = at / bt;
      return bt * sqrtf(1.0f + ct * ct);
   }
   return 0.0f;
}

// Golub-Reinsch SVD of the m x n row-major matrix a, m >= n (Numerical Recipes
// svdcmp). On success a holds U (m x n, orthonormal columns for the nonzero
// singular values), w the n singular values sorted in descending order, and v
// the n x n matrix V, so that A = U diag(w) V^T. v and w are overwritten.
// Returns false, with the outputs unspecified, if the QR iteration has not
// converged after 30 sweeps for some singular value.
static bool GolubReinschSVD(float *a, int m, int n, float *w, float *v) {
	int flag, i, its, j, jj, k;
	int nm = 0;
	// l is always assigned (l = i at the end of each iteration) before the
	// i < n - 1 block reads it; GCC cannot prove that, so initialize it.
	int l = 0;
	float anorm, c, f, g, h, s, scale, x, y, z;
	float tmp;
	const int maxIter = 30;
	std::vector<float> rv1(n, 0.0f);

	g = scale = anorm = 0.0f;

	// Householder reduction to bidiagonal form.
	for (i = 0; i < n; i++) {
		l = i + 1;
		rv1[i] = scale * g;
		g = s = scale = 0.0f;

		if (i < m) {
			for (k = i; k < m; k++) {
				scale += fabs(a[k * n + i]);
			}

			if (scale) {
				for (k = i; k < m; k++) {
					a[k * n + i] /= scale;
					s += a[k * n + i] * a[k * n + i];
				}
				f = a[i * n + i];
				g = -NR_SIGN(sqrtf(s), f);
				h = f * g - s;
				a[i * n + i] = f - g;
				for (j = l; j < n; j++) {
					for (s = 0.0f, k = i; k < m; k++) {
						s += a[k * n + i] * a[k * n + j];
					}
					f = s / h;
					for (k = i; k < m; k++) {
						a[k * n + j] += f * a[k * n + i];
					}
				}
				for (k = i; k < m; k++) {
					a[k * n + i] *= scale;
				}
			}
		}

		w[i] = scale * g;
		g = s = scale = 0.0f;

		if (i < m && i != n - 1) {
			for (k = l; k < n; k++) {
				scale += fabs(a[i * n + k]);
			}
			if (scale) {
				for (k = l; k < n; k++) {
					a[i * n + k] /= scale;
					s += a[i * n + k] * a[i * n + k];
				}

				f = a[i * n + l];
				g = -NR_SIGN(sqrtf(s), f);
				h = f * g - s;
				a[i * n + l] = f - g;
				for (k = l; k < n; k++) {
					rv1[k] = a[i * n + k] / h;
				}

				for (j = l; j < m; j++) {
					for (s = 0.0f, k = l; k < n; k++) {
						s += a[j * n + k] * a[i * n + k];
					}

					for (k = l; k < n; k++) {
						a[j * n + k] += s * rv1[k];
					}
				}

				for (k = l; k < n; k++) {
					a[i * n + k] *= scale;
				}
			}
		}

		tmp = fabs(w[i]) + fabs(rv1[i]);
		anorm = std::max(anorm, tmp);
	}

	// Accumulation of the right-hand transformations.
	for (i = n - 1; i >= 0; i--) {
		if (i < n - 1) {
			if (g) {
				for (j = l; j < n; j++) {
					v[j * n + i] = (a[i * n + j] / a[i * n + l]) / g;
				}
				for (j = l; j < n; j++) {
					for (s = 0.0f, k = l; k < n; k++) {
						s += a[i * n + k] * v[k * n + j];
					}
					for (k = l; k < n; k++) {
						v[k * n + j] += s * v[k * n + i];
					}
				}
			}
			for (j = l; j < n; j++) {
				v[i * n + j] = v[j * n + i] = 0.0f;
			}
		}
		v[i * n + i] = 1.0f;
		g = rv1[i];
		l = i;
	}

	// Accumulation of the left-hand transformations.
	for (i = std::min(n, m) - 1; i >= 0; i--) {
		l = i + 1;
		g = w[i];
		for (j = l; j < n; j++) {
			a[i * n + j] = 0.0f;
		}

		if (g) {
			g = 1.0f / g;
			for (j = l; j < n; j++) {
				for (s = 0.0f, k = l; k < m; k++) {
					s += a[k * n + i] * a[k * n + j];
				}
				f = (s / a[i * n + i]) * g;
				for (k = i; k < m; k++) {
					a[k * n + j] += f * a[k * n + i];
				}
			}
			for (j = i; j < m; j++) {
				a[j * n + i] *= g;
			}
		} else {
			for (j = i; j < m; j++) {
				a[j * n + i] = 0.0f;
			}
		}

		a[i * n + i]++;
	}

	// Diagonalization of the bidiagonal form: QR iteration per singular value.
	for (k = n - 1; k >= 0; k--) {
		for (its = 0;; its++) {
			flag = 1;
			for (l = k; l >= 0; l--) {
				nm = l - 1;
				// rv1[0] is always 0, so the loop ends before nm = -1 is used.
				if (fabs(rv1[l]) + anorm == anorm) {
					flag = 0;
					break;
				}
				if (fabs(w[nm]) + anorm == anorm) {
					break;
				}
			}

			if (flag) {
				c = 0.0f;
				s = 1.0f;
				for (i = l; i <= k; i++) {
					f = s * rv1[i];
					rv1[i] = c * rv1[i];
					if (fabs(f) + anorm == anorm) {
						break;
					}
					g = w[i];
					h = PYTHAG(f, g);
					w[i] = h;
					h = 1.0f / h;
					c = g * h;
					s = (-f * h);
					for (j = 0; j < m; j++) {
						y = a[j * n + nm];
						z = a[j * n + i];
						a[j * n + nm] = y * c + z * s;
						a[j * n + i] = z * c - y * s;
					}
				}
			}
			z = w[k];
			if (l == k) {
				if (z < 0.0f) {
					w[k] = -z;
					for (j = 0; j < n; j++) {
						v[j * n + k] = -v[j * n + k];
					}
				}
				break;
			}

			if (its == maxIter) {
				return false;
			}

			x = w[l];
			nm = k - 1;
			y = w[nm];
			g = rv1[nm];
			h = rv1[k];
			f = ((y - z) * (y + z) + (g - h) * (g + h)) / (2.0f * h * y);
			g = PYTHAG(f, 1.0f);
			f = ((x - z) * (x + z) + h * ((y / (f + NR_SIGN(g, f))) - h)) / x;
			c = s = 1.0f;
			for (j = l; j <= nm; j++) {
				i = j + 1;
				g = rv1[i];
				y = w[i];
				h = s * g;
				g = c * g;
				z = PYTHAG(f, h);
				rv1[j] = z;
				c = f / z;
				s = h / z;
				f = x * c + g * s;
				g = g * c - x * s;
				h = y * s;
				y *= c;
				for (jj = 0; jj < n; jj++) {
					x = v[jj * n + j];
					z = v[jj * n + i];
					v[jj * n + j] = x * c + z * s;
					v[jj * n + i] = z * c - x * s;
				}
				z = PYTHAG(f, h);
				w[j] = z;
				if (z) {
					z = 1.0f / z;
					c = f * z;
					s = h * z;
				}
				f = (c * g) + (s * y);
				x = (c * y) - (s * g);
				for (jj = 0; jj < m; jj++) {
					y = a[jj * n + j];
					z = a[jj * n + i];
					a[jj * n + j] = y * c + z * s;
					a[jj * n + i] = z * c - y * s;
				}
			}
			rv1[l] = 0.0f;
			rv1[k] = f;
			w[k] = x;
		}
	}

	// Sort the singular values in descending order (selection sort; the
	// matrices are small), applying the same column permutation to U and V.
	for (i = 0; i < n; i++) {
		int i_max = i;
		for (j = i + 1; j < n; j++) {
			if (w[j] > w[i_max]) {
				i_max = j;
			}
		}
		if (i_max == i) {
			continue;
		}
		std::swap(w[i], w[i_max]);
		for (j = 0; j < m; j++) {
			std::swap(a[j * n + i], a[j * n + i_max]);
		}
		for (j = 0; j < n; j++) {
			std::swap(v[j * n + i], v[j * n + i_max]);
		}
	}

	return true;
}

/* Singular value decomposition A = U diag(W) V^T of this nrows x ncols matrix,
 * A in any shape, with k = min(nrows, ncols):
 *   *out  (U) is nrows x k,
 *   *gain (W) is k x k, diagonal, with the singular values >= 0 in descending
 *             order down the diagonal,
 *   *in   (V) is ncols x k.
 * The columns of U and V are orthonormal for every nonzero singular value; for
 * a zero singular value the matching column of U (or V, for a wide matrix) is
 * not guaranteed to be orthonormal or unique.
 * For a symmetric positive semi-definite matrix U equals V, and its columns
 * are the eigenvectors in the order of the eigenvalues in W.
 * Returns false, leaving the outputs unspecified, if the matrix is empty or
 * the iteration does not converge.
 *
 * Golub-Reinsch, from Numerical Recipes. It can be used to find an orthonormal
 * basis to fit a dataset: subtract the mean, form the covariance matrix
 * C = B' * B / N, and take its SVD; the columns of U are the principal axes,
 * most principal first.
 */
bool Matrix2D::SVD(Matrix2D *out, Matrix2D *gain, Matrix2D *in) const {
	if (nrows <= 0 || ncols <= 0) {
		return false;
	}
	const int k = std::min(nrows, ncols);
	std::vector<float> w(k, 0.0f);
	bool ok;
	if (nrows >= ncols) {
		*out = Matrix2D(*this);
		*in = Matrix2D(ncols, ncols);
		*in = 0.0f;
		ok = GolubReinschSVD(out->data, nrows, ncols, w.data(), in->data);
	} else {
		// A' = V W U' is tall: decompose it and swap the roles of U and V.
		Matrix2D u = Transpose();
		Matrix2D v(nrows, nrows);
		v = 0.0f;
		ok = GolubReinschSVD(u.data, ncols, nrows, w.data(), v.data);
		*out = v;
		*in = u;
	}
	*gain = Matrix2D(k, k);
	*gain = 0.0f;
	for (int i = 0; i < k; i++) {
		gain->data[i * k + i] = w[i];
	}
	return ok;
}

// --------------------------------------------------------------------------- 

std::ostream& operator<<(std::ostream& stream, const CPoint3D& p) {
	
	stream << std::fixed << std::showpoint << std::setprecision(4) <<
		   p.x << ", " << p.y << ", " << p.z;

	return stream;
}

/* ------------------------------------------------------------------------- */

void GenerateOctahedron(int nlevels,
						float **verts,
						int& nverts,
						int **faces,
						int& nfaces,
						float **normals) {

	vidx_map_t vidx_map;
	int nfaces_so_far = 0;

	nverts = (2 << (2 * nlevels + 1)) + 2;
	nfaces = 2 << (2 * nlevels + 2);

	CPoint3D *face_normals = new CPoint3D[nfaces];

	*verts = new float[nverts * 3];
	*faces = new int[nfaces * 3];
	*normals = new float[nverts * 3];

	CPoint3D octaverts[6] = {
		CPoint3D(0.0f, 1.0f, 0.0f),
		CPoint3D(-1.0f, 0.0f, 0.0f),
		CPoint3D(0.0f, 0.0f, -1.0f),
		CPoint3D(0.0f, -1.0f, 0.0f),
		CPoint3D(1.0f, 0.0f, 0.0f),
		CPoint3D(0.0f, 0.0f, 1.0f)
	};

	// The geometry will definitely contain the initial vertices.
	IssueVertexOcta(*verts, vidx_map, octaverts[0]);
	IssueVertexOcta(*verts, vidx_map, octaverts[1]);
	IssueVertexOcta(*verts, vidx_map, octaverts[2]);
	IssueVertexOcta(*verts, vidx_map, octaverts[3]);
	IssueVertexOcta(*verts, vidx_map, octaverts[4]);
	IssueVertexOcta(*verts, vidx_map, octaverts[5]);

	// Now issue the eight faces for subdividing.
	IssueTriangleOcta(*verts, vidx_map, *faces, nlevels, nfaces_so_far,
					  octaverts[0], octaverts[1], octaverts[2]);
	IssueTriangleOcta(*verts, vidx_map, *faces, nlevels, nfaces_so_far,
					  octaverts[1], octaverts[3], octaverts[2]);
	IssueTriangleOcta(*verts, vidx_map, *faces, nlevels, nfaces_so_far,
					  octaverts[0], octaverts[2], octaverts[4]);
	IssueTriangleOcta(*verts, vidx_map, *faces, nlevels, nfaces_so_far,
					  octaverts[2], octaverts[3], octaverts[4]);
	IssueTriangleOcta(*verts, vidx_map, *faces, nlevels, nfaces_so_far,
					  octaverts[0], octaverts[4], octaverts[5]);
	IssueTriangleOcta(*verts, vidx_map, *faces, nlevels, nfaces_so_far,
					  octaverts[4], octaverts[3], octaverts[5]);
	IssueTriangleOcta(*verts, vidx_map, *faces, nlevels, nfaces_so_far,
					  octaverts[0], octaverts[5], octaverts[1]);
	IssueTriangleOcta(*verts, vidx_map, *faces, nlevels, nfaces_so_far,
					  octaverts[5], octaverts[3], octaverts[1]);

	CPoint3D vec0;
	CPoint3D vec1;
	CPoint3D vert0;
	CPoint3D vert1;
	CPoint3D vert2;

	int fi;
	for (fi = 0; fi < nfaces; ++fi) {
		vert0 = CPoint3D((*verts)[(*faces)[fi * 3 + 0] * 3 + 0],
						 (*verts)[(*faces)[fi * 3 + 0] * 3 + 1],
						 (*verts)[(*faces)[fi * 3 + 0] * 3 + 2]);
		vert1 = CPoint3D((*verts)[(*faces)[fi * 3 + 1] * 3 + 0],
						 (*verts)[(*faces)[fi * 3 + 1] * 3 + 1],
						 (*verts)[(*faces)[fi * 3 + 1] * 3 + 2]);
		vert2 = CPoint3D((*verts)[(*faces)[fi * 3 + 2] * 3 + 0],
						 (*verts)[(*faces)[fi * 3 + 2] * 3 + 1],
						 (*verts)[(*faces)[fi * 3 + 2] * 3 + 2]);

		vec0 = vert0 - vert1;
		vec1 = vert2 - vert1;

		CrossProduct3D(&vec1, &vec0, &face_normals[fi]);
		Normalize3D(&face_normals[fi]);
	}

	int vi;
	CPoint3D *tmp_normals = new CPoint3D[nverts];

	for (vi = 0; vi < nverts; ++vi) {
		tmp_normals[vi] = CPoint3D(0.0f, 0.0f, 0.0f);
	}

	for (fi = 0; fi < nfaces; ++fi) {
		for (vi = 0; vi <= 2; ++vi) {
			tmp_normals[(*faces)[fi * 3 + vi]] += face_normals[fi];
		}
	}

	delete[] face_normals;
	face_normals = NULL;

	for (vi = 0; vi < nverts; ++vi) {
		Normalize3D(&tmp_normals[vi]);
		(*normals)[vi * 3 + 0] = tmp_normals[vi].x;
		(*normals)[vi * 3 + 1] = tmp_normals[vi].y;
		(*normals)[vi * 3 + 2] = tmp_normals[vi].z;
	}

	delete[] tmp_normals;
	tmp_normals = NULL;

}

/* ------------------------------------------------------------------------- */

void IssueVertexOcta(float *verts,
					 vidx_map_t& vidx_map,
					 const CPoint3D& v) {

	std::ostringstream outs;

	outs << std::fixed << v.x << "," << v.y << "," << v.z;

	if (vidx_map.find(outs.str()) == vidx_map.end()) {
		verts[vidx_map.size() * 3 + 0] = v.x;
		verts[vidx_map.size() * 3 + 1] = v.y;
		verts[vidx_map.size() * 3 + 2] = v.z;
		vidx_map.insert(std::pair<std::string, int>(outs.str(), (int) vidx_map.size()));
	}

}

/* ------------------------------------------------------------------------- */

void IssueTriangleOcta(float *verts,
					   vidx_map_t& vidx_map,
					   int *faces,
					   int level,
					   int& nfaces_so_far,
					   const CPoint3D& v0,
					   const CPoint3D& v1,
					   const CPoint3D& v2) {

	// Base case.  We've reached the face level.
	if (level == 0) {
		std::ostringstream outs;
		vidx_map_t::iterator it0, it1, it2;

		outs << std::fixed << v0.x << "," << v0.y << "," << v0.z;
		it0 = vidx_map.find(outs.str());
		if (it0 == vidx_map.end()) {
			std::cout << "Bad: outs.str(): " << outs.str() << std::endl;
		}
		outs.str("");

		outs << std::fixed << v1.x << "," << v1.y << "," << v1.z;
		it1 = vidx_map.find(outs.str());
		if (it1 == vidx_map.end()) {
			std::cout << "Bad: outs.str(): " << outs.str() << std::endl;
		}
		outs.str("");

		outs << std::fixed << v2.x << "," << v2.y << "," << v2.z;
		it2 = vidx_map.find(outs.str());
		if (it2 == vidx_map.end()) {
			std::cout << "Bad: outs.str(): " << outs.str() << std::endl;
		}
		outs.str("");

		faces[nfaces_so_far * 3 + 0] = it1->second;
		faces[nfaces_so_far * 3 + 1] = it0->second;
		faces[nfaces_so_far * 3 + 2] = it2->second;
		++nfaces_so_far;
	}

	// Recursive case.  This face need to be decomposed into four subtriangles.
	else {
		CPoint3D v3 = (v0 + v1) * 0.5f;
		CPoint3D v4 = (v1 + v2) * 0.5f;
		CPoint3D v5 = (v2 + v0) * 0.5f;
		Normalize3D(&v3);
		Normalize3D(&v4);
		Normalize3D(&v5);
		IssueVertexOcta(verts, vidx_map, v3);
		IssueVertexOcta(verts, vidx_map, v4);
		IssueVertexOcta(verts, vidx_map, v5);
		IssueTriangleOcta(verts, vidx_map, faces, level - 1, nfaces_so_far, v0, v3, v5);
		IssueTriangleOcta(verts, vidx_map, faces, level - 1, nfaces_so_far, v3, v4, v5);
		IssueTriangleOcta(verts, vidx_map, faces, level - 1, nfaces_so_far, v3, v1, v4);
		IssueTriangleOcta(verts, vidx_map, faces, level - 1, nfaces_so_far, v5, v4, v2);
	}

}

/* ------------------------------------------------------------------------- */

