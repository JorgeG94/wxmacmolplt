#include "Globals.h"
#include "mmp_gl.h"
#include "mmp_gl.h"
#include "MyTypes.h"
#include "GLRenderCache.h"

#include <cstddef>

namespace {

GLRenderCache * current_cache = NULL;

void SetPointers(const char * base) {
	glVertexPointer(3, GL_FLOAT, sizeof(SurfaceVertex), base + offsetof(SurfaceVertex, px));
	glNormalPointer(GL_FLOAT, sizeof(SurfaceVertex), base + offsetof(SurfaceVertex, nx));
	glColorPointer(4, GL_FLOAT, sizeof(SurfaceVertex), base + offsetof(SurfaceVertex, r));
}

// Enables the vertex/normal/colour arrays and preserves the current colour
// and normal, which drawing from a colour array leaves undefined.
class ArrayState {
public:
	ArrayState() {
		glPushAttrib(GL_CURRENT_BIT);
		glPushClientAttrib(GL_CLIENT_VERTEX_ARRAY_BIT);
		glEnableClientState(GL_VERTEX_ARRAY);
		glEnableClientState(GL_NORMAL_ARRAY);
		glEnableClientState(GL_COLOR_ARRAY);
	}
	~ArrayState() {
		glPopClientAttrib();
		glPopAttrib();
	}
};

void FillTransparentVertices(const myGLTriangle * tris, long count,
							 std::vector<SurfaceVertex> & out) {
	out.resize(3 * count);
	for (long i = 0; i < count; i++) {
		const myGLTriangle & t = tris[i];
		SurfaceVertex * v = &out[3 * i];
		v[0] = SurfaceVertex{t.v1.x, t.v1.y, t.v1.z, t.n1.x, t.n1.y, t.n1.z, t.r1, t.g1, t.b1, t.a1};
		v[1] = SurfaceVertex{t.v2.x, t.v2.y, t.v2.z, t.n2.x, t.n2.y, t.n2.z, t.r2, t.g2, t.b2, t.a2};
		v[2] = SurfaceVertex{t.v3.x, t.v3.y, t.v3.z, t.n3.x, t.n3.y, t.n3.z, t.r3, t.g3, t.b3, t.a3};
	}
}

}  // namespace

GLRenderCache::GLRenderCache()
	: frameNumber(0), transparentSource(NULL), transparentCount(0), transparentOrderDirty(true),
	  transparentVertexBuffer(0), transparentIndexBuffer(0) {
}

GLRenderCache::~GLRenderCache() {
	if (current_cache == this) current_cache = NULL;
}

bool GLRenderCache::HaveBuffers() const {
	return GLEW_VERSION_1_5 != 0;
}

void GLRenderCache::DeletePendingBuffers() {
	if (!pendingDeletes.empty()) {
		if (HaveBuffers())
			glDeleteBuffers((GLsizei) pendingDeletes.size(), &pendingDeletes[0]);
		pendingDeletes.clear();
	}
}

void GLRenderCache::ReleaseMesh(const Mesh & mesh) {
	if (mesh.buffer) pendingDeletes.push_back(mesh.buffer);
}

void GLRenderCache::BeginFrame() {
	++frameNumber;
	for (std::map<Key, Mesh>::iterator it = meshes.begin(); it != meshes.end();) {
		if (frameNumber - it->second.lastUsedFrame > kMaxUnusedFrames) {
			ReleaseMesh(it->second);
			meshes.erase(it++);
		} else {
			++it;
		}
	}
	DeletePendingBuffers();
}

void GLRenderCache::Invalidate() {
	for (std::map<Key, Mesh>::iterator it = meshes.begin(); it != meshes.end(); ++it) {
		if (it->second.buffer) pendingDeletes.push_back(it->second.buffer);
	}
	meshes.clear();

	if (transparentVertexBuffer) pendingDeletes.push_back(transparentVertexBuffer);
	if (transparentIndexBuffer) pendingDeletes.push_back(transparentIndexBuffer);
	transparentVertexBuffer = transparentIndexBuffer = 0;
	transparentSource = NULL;
	transparentCount = 0;
	transparentOrderDirty = true;
	transparentVertices.clear();
	transparentIndices.clear();
}

void GLRenderCache::DrawVertices(const SurfaceVertex * verts, long count) {
	if (count <= 0) return;
	ArrayState state;
	SetPointers(reinterpret_cast<const char *>(verts));
	glDrawArrays(GL_TRIANGLES, 0, (GLsizei) count);
}

void GLRenderCache::DrawTriangles(const Key & key, const Builder & build) {
	std::map<Key, Mesh>::iterator it = meshes.find(key);
	if (it == meshes.end()) {
		Mesh mesh;
		mesh.buffer = 0;
		std::vector<SurfaceVertex> verts;
		build(verts);
		mesh.vertexCount = (long) verts.size();
		if (HaveBuffers() && !verts.empty()) {
			glGenBuffers(1, &mesh.buffer);
			glBindBuffer(GL_ARRAY_BUFFER, mesh.buffer);
			glBufferData(GL_ARRAY_BUFFER, verts.size() * sizeof(SurfaceVertex),
						 &verts[0], GL_STATIC_DRAW);
			glBindBuffer(GL_ARRAY_BUFFER, 0);
		} else {
			mesh.clientCopy.swap(verts);
		}
		// A new revision of a surface makes its older meshes unreachable.
		for (std::map<Key, Mesh>::iterator old = meshes.begin(); old != meshes.end();) {
			if (old->first.surfaceId == key.surfaceId &&
				old->first.meshRevision != key.meshRevision) {
				ReleaseMesh(old->second);
				meshes.erase(old++);
			} else {
				++old;
			}
		}
		mesh.lastUsedFrame = frameNumber;
		it = meshes.insert(std::make_pair(key, mesh)).first;
	}
	it->second.lastUsedFrame = frameNumber;

	const Mesh & mesh = it->second;
	if (mesh.vertexCount <= 0) return;
	if (mesh.buffer) {
		ArrayState state;
		glBindBuffer(GL_ARRAY_BUFFER, mesh.buffer);
		SetPointers(NULL);
		glDrawArrays(GL_TRIANGLES, 0, (GLsizei) mesh.vertexCount);
		glBindBuffer(GL_ARRAY_BUFFER, 0);
	} else {
		DrawVertices(&mesh.clientCopy[0], mesh.vertexCount);
	}
}

void GLRenderCache::DrawTransparent(const myGLTriangle * tris, const long * order, long count) {
	if (count <= 0 || !tris || !order) return;
	const bool buffers = HaveBuffers();

	// The triangle list is rebuilt (new allocation) whenever surfaces change,
	// after ReleaseLists() has invalidated this cache.
	if (tris != transparentSource || count != transparentCount) {
		if (transparentVertexBuffer) pendingDeletes.push_back(transparentVertexBuffer);
		if (transparentIndexBuffer) pendingDeletes.push_back(transparentIndexBuffer);
		transparentVertexBuffer = transparentIndexBuffer = 0;
		DeletePendingBuffers();

		FillTransparentVertices(tris, count, transparentVertices);
		if (buffers) {
			glGenBuffers(1, &transparentVertexBuffer);
			glBindBuffer(GL_ARRAY_BUFFER, transparentVertexBuffer);
			glBufferData(GL_ARRAY_BUFFER, transparentVertices.size() * sizeof(SurfaceVertex),
						 &transparentVertices[0], GL_STATIC_DRAW);
			glBindBuffer(GL_ARRAY_BUFFER, 0);
			glGenBuffers(1, &transparentIndexBuffer);
			std::vector<SurfaceVertex>().swap(transparentVertices);
		}
		transparentSource = tris;
		transparentCount = count;
		transparentOrderDirty = true;
	}

	if (transparentOrderDirty) {
		transparentIndices.resize(3 * count);
		for (long i = 0; i < count; i++) {
			const unsigned int t = (unsigned int) order[i];
			transparentIndices[3 * i] = 3 * t;
			transparentIndices[3 * i + 1] = 3 * t + 1;
			transparentIndices[3 * i + 2] = 3 * t + 2;
		}
		if (buffers) {
			glBindBuffer(GL_ELEMENT_ARRAY_BUFFER, transparentIndexBuffer);
			glBufferData(GL_ELEMENT_ARRAY_BUFFER, transparentIndices.size() * sizeof(unsigned int),
						 &transparentIndices[0], GL_STREAM_DRAW);
			glBindBuffer(GL_ELEMENT_ARRAY_BUFFER, 0);
		}
		transparentOrderDirty = false;
	}

	ArrayState state;
	if (buffers) {
		glBindBuffer(GL_ARRAY_BUFFER, transparentVertexBuffer);
		glBindBuffer(GL_ELEMENT_ARRAY_BUFFER, transparentIndexBuffer);
		SetPointers(NULL);
		glDrawElements(GL_TRIANGLES, (GLsizei) (3 * count), GL_UNSIGNED_INT, NULL);
		glBindBuffer(GL_ELEMENT_ARRAY_BUFFER, 0);
		glBindBuffer(GL_ARRAY_BUFFER, 0);
	} else {
		SetPointers(reinterpret_cast<const char *>(&transparentVertices[0]));
		glDrawElements(GL_TRIANGLES, (GLsizei) (3 * count), GL_UNSIGNED_INT, &transparentIndices[0]);
	}
}

unsigned int GLRenderCache::UnitCylinderList(int slices, int stacks) {
	const std::pair<int, int> key(slices, stacks);
	std::map<std::pair<int, int>, unsigned int>::const_iterator it = cylinderLists.find(key);
	if (it != cylinderLists.end()) return it->second;

	GLuint list = glGenLists(1);
	if (list) {
		GLUquadric * quadric = gluNewQuadric();
		glNewList(list, GL_COMPILE);
		gluCylinder(quadric, 1.0, 1.0, 1.0, slices, stacks);
		glEndList();
		gluDeleteQuadric(quadric);
	}
	cylinderLists[key] = list;
	return list;
}

GLRenderCache * GLRenderCache::Current() {
	return current_cache;
}

GLRenderCache::Scope::Scope(GLRenderCache * cache) : previous(current_cache) {
	current_cache = cache;
}

GLRenderCache::Scope::~Scope() {
	current_cache = previous;
}
