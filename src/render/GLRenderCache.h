/*
 * GLRenderCache: per-window OpenGL resources that would otherwise be rebuilt
 * on every frame.
 *
 * - Surface triangle meshes live in vertex buffers, uploaded once instead of
 *   being re-sent vertex by vertex with glBegin/glEnd.
 * - Unit cylinders (one display list per tessellation quality) replace
 *   per-bond gluCylinder calls; they never depend on molecule data.
 *
 * One cache belongs to each MolDisplayWin (each window has its own GL
 * context). Entries are dropped by Invalidate(), which MolDisplayWin calls
 * from ReleaseLists(): the same signal the transparent triangle list already
 * depends on whenever surfaces change. Meshes are keyed on surface identity and
 * mesh revision, so a changed surface misses the cache by itself; stale
 * revisions and meshes unused for a few frames are evicted. Buffer deletion is deferred to
 * BeginFrame() so GL calls only happen while the window's context is current.
 */

#ifndef GLRENDERCACHE_H
#define GLRENDERCACHE_H

#include <cstddef>
#include <functional>
#include <map>
#include <tuple>
#include <vector>

class myGLTriangle;

struct SurfaceVertex {
	float px, py, pz;
	float nx, ny, nz;
	float r, g, b, a;
};

class GLRenderCache {
public:
	/// Identifies one surface mesh: which surface and revision of its data,
	/// which part of the triangle list, and every parameter that affects the
	/// generated vertices. Holds no addresses: the scene is rebuilt on every
	/// draw, so only a surface id plus mesh revision (SceneSurface) names the
	/// same data across frames.
	struct Key {
		unsigned long long surfaceId;
		unsigned long long meshRevision;
		long firstTriangle;			// start of this part in the triangle list
		long triangleCount;
		unsigned long long positiveColor;	// packed
		unsigned long long negativeColor;	// packed
		float maxValue;				// max surface value
		float alpha;
		bool useNormals;			// surface normals instead of face normals
		bool useValues;				// colour per vertex by surface value
		bool rgbColoration;
		bool invertColoration;

		bool operator<(const Key & other) const {
			return Tie() < other.Tie();
		}
	private:
		std::tuple<unsigned long long, unsigned long long, long, long,
				   unsigned long long, unsigned long long, float, float,
				   bool, bool, bool, bool> Tie() const {
			return std::make_tuple(surfaceId, meshRevision, firstTriangle,
				triangleCount, positiveColor, negativeColor, maxValue, alpha,
				useNormals, useValues, rgbColoration, invertColoration);
		}
	};

	typedef std::function<void(std::vector<SurfaceVertex> &)> Builder;

	GLRenderCache();
	~GLRenderCache();	// makes no GL calls; buffers die with the context

	/// Call at the start of drawing, with this window's context current.
	/// Starts a new frame: meshes not drawn for kMaxUnusedFrames frames (a
	/// deleted surface, a parameter set no longer used) are released.
	void BeginFrame();
	/// Meshes in the cache; for tests and diagnostics.
	size_t MeshCount() const { return meshes.size(); }
	/// Drop all cached meshes. Safe to call without a current context.
	void Invalidate();

	/// Draw the mesh for key as GL_TRIANGLES, building and uploading it first
	/// if it is not cached.
	void DrawTriangles(const Key & key, const Builder & build);

	/// Note that the transparent triangle order changed and must be re-uploaded.
	void TransparentOrderChanged() { transparentOrderDirty = true; }
	/// Draw transparent triangles in the given back-to-front order.
	void DrawTransparent(const myGLTriangle * tris, const long * order, long count);

	/// Display list of a gluCylinder of radius 1 and length 1 along +z with
	/// the given tessellation. Built on first use; not affected by
	/// Invalidate(). Scale it non-uniformly, so GL_NORMALIZE must be on.
	unsigned int UnitCylinderList(int slices, int stacks);

	/// Draw vertices straight from client memory (no caching).
	static void DrawVertices(const SurfaceVertex * verts, long count);

	/// The cache of the window currently drawing, or NULL.
	static GLRenderCache * Current();

	/// Makes a cache current for the lifetime of the scope.
	class Scope {
	public:
		explicit Scope(GLRenderCache * cache);
		~Scope();
	private:
		GLRenderCache * previous;
	};

private:
	struct Mesh {
		unsigned int buffer;	// 0 when VBOs are unavailable
		long vertexCount;
		std::vector<SurfaceVertex> clientCopy;	// used only without VBOs
		unsigned long long lastUsedFrame;
	};

	static const unsigned long long kMaxUnusedFrames = 3;

	/// Frees the buffers queued by Invalidate() and eviction.
	void DeletePendingBuffers();
	void ReleaseMesh(const Mesh & mesh);

	bool HaveBuffers() const;

	std::map<Key, Mesh> meshes;
	std::map<std::pair<int, int>, unsigned int> cylinderLists;
	std::vector<unsigned int> pendingDeletes;
	unsigned long long frameNumber;

	const myGLTriangle * transparentSource;
	long transparentCount;
	bool transparentOrderDirty;
	unsigned int transparentVertexBuffer;
	unsigned int transparentIndexBuffer;
	std::vector<SurfaceVertex> transparentVertices;	// used only without VBOs
	std::vector<unsigned int> transparentIndices;

	GLRenderCache(const GLRenderCache &);
	GLRenderCache & operator=(const GLRenderCache &);
};

#endif
