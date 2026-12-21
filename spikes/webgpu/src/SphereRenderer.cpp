#include "SphereRenderer.h"
#include "Math.h"
#include <webgpu/wgpu.h>
#include <cstdio>
#include <cstring>
#include <cstdlib>

namespace {

const char *kShader = R"WGSL(
struct Uniforms {
	proj : mat4x4<f32>,
	view : mat4x4<f32>,
	light : vec4<f32>,   // view-space direction towards the light
};
@group(0) @binding(0) var<uniform> u : Uniforms;

struct VOut {
	@builtin(position) pos : vec4<f32>,
	@location(0) center : vec3<f32>,
	@location(1) radius : f32,
	@location(2) color : vec3<f32>,
	@location(3) vpos : vec3<f32>,
};

@vertex
fn vs_main(@builtin(vertex_index) vi : u32,
           @location(0) pr : vec4<f32>,
           @location(1) color : vec4<f32>) -> VOut {
	let c = (u.view * vec4<f32>(pr.xyz, 1.0)).xyz;
	let r = pr.w;
	let d = length(c);
	// Half extent of the sphere's silhouette on the plane through its centre,
	// with a margin for off-axis stretching.
	let s = r * d / sqrt(max(d * d - r * r, 1e-4)) * 1.15;
	let corner = vec2<f32>(f32(vi & 1u), f32(vi >> 1u)) * 2.0 - vec2<f32>(1.0, 1.0);
	let p = vec3<f32>(c.xy + corner * s, c.z);
	var o : VOut;
	o.pos = u.proj * vec4<f32>(p, 1.0);
	o.center = c;
	o.radius = r;
	o.color = color.rgb;
	o.vpos = p;
	return o;
}

struct FOut {
	@location(0) color : vec4<f32>,
	@builtin(frag_depth) depth : f32,
};

@fragment
fn fs_main(in : VOut) -> FOut {
	// Ray from the eye through this pixel against the exact sphere.
	let dir = normalize(in.vpos);
	let b = dot(dir, in.center);
	let disc = b * b - (dot(in.center, in.center) - in.radius * in.radius);
	if (disc < 0.0) { discard; }
	let t = b - sqrt(disc);
	let hit = dir * t;
	let n = normalize(hit - in.center);
	let clip = u.proj * vec4<f32>(hit, 1.0);

	let l = normalize(u.light.xyz);
	let diff = max(dot(n, l), 0.0);
	let h = normalize(l - dir);
	let spec = pow(max(dot(n, h), 0.0), 48.0) * 0.45;
	var o : FOut;
	o.color = vec4<f32>(in.color * (0.18 + 0.82 * diff) + vec3<f32>(spec), 1.0);
	o.depth = clip.z / clip.w;
	return o;
}
)WGSL";

WGPUStringView sv(const char *s) { return WGPUStringView{s, WGPU_STRLEN}; }
std::string str(WGPUStringView v) {
	if (!v.data) return {};
	return std::string(v.data, v.length == WGPU_STRLEN ? strlen(v.data) : v.length);
}

struct Uniforms { float proj[16], view[16], light[4]; };

void OnError(WGPUDevice const *, WGPUErrorType type, WGPUStringView msg, void *, void *) {
	fprintf(stderr, "wgpu error (%d): %s\n", int(type), str(msg).c_str());
}
void OnLost(WGPUDevice const *, WGPUDeviceLostReason reason, WGPUStringView msg, void *, void *) {
	if (reason != WGPUDeviceLostReason_Destroyed)
		fprintf(stderr, "wgpu device lost (%d): %s\n", int(reason), str(msg).c_str());
}

struct AdapterResult { WGPUAdapter adapter = nullptr; bool done = false; std::string msg; };
void OnAdapter(WGPURequestAdapterStatus st, WGPUAdapter a, WGPUStringView msg, void *u1, void *) {
	auto *r = static_cast<AdapterResult *>(u1);
	r->done = true;
	if (st == WGPURequestAdapterStatus_Success) r->adapter = a; else r->msg = str(msg);
}
struct DeviceResult { WGPUDevice device = nullptr; bool done = false; std::string msg; };
void OnDevice(WGPURequestDeviceStatus st, WGPUDevice d, WGPUStringView msg, void *u1, void *) {
	auto *r = static_cast<DeviceResult *>(u1);
	r->done = true;
	if (st == WGPURequestDeviceStatus_Success) r->device = d; else r->msg = str(msg);
}
struct MapResult { bool done = false; bool ok = false; };
void OnMap(WGPUMapAsyncStatus st, WGPUStringView, void *u1, void *) {
	auto *r = static_cast<MapResult *>(u1);
	r->done = true;
	r->ok = st == WGPUMapAsyncStatus_Success;
}

uint32_t lcg(uint32_t &s) { s = s * 1664525u + 1013904223u; return s >> 8; }
float frand(uint32_t &s) { return float(lcg(s) & 0xFFFF) / 65535.0f; }

} // namespace

SphereRenderer::~SphereRenderer() {
	if (bindGroup_) wgpuBindGroupRelease(bindGroup_);
	if (instances_) wgpuBufferRelease(instances_);
	if (uniform_) wgpuBufferRelease(uniform_);
	if (depthView_) wgpuTextureViewRelease(depthView_);
	if (depthTex_) wgpuTextureRelease(depthTex_);
	if (pipeline_) wgpuRenderPipelineRelease(pipeline_);
	if (pl_) wgpuPipelineLayoutRelease(pl_);
	if (bgl_) wgpuBindGroupLayoutRelease(bgl_);
	if (shader_) wgpuShaderModuleRelease(shader_);
	if (queue_) wgpuQueueRelease(queue_);
	if (surface_) { wgpuSurfaceUnconfigure(surface_); wgpuSurfaceRelease(surface_); }
	if (device_) wgpuDeviceRelease(device_);
	if (adapter_) wgpuAdapterRelease(adapter_);
	if (instance_) wgpuInstanceRelease(instance_);
}

bool SphereRenderer::CreateInstance() {
	WGPUInstanceDescriptor id = WGPU_INSTANCE_DESCRIPTOR_INIT;
	instance_ = wgpuCreateInstance(&id);
	return instance_ != nullptr;
}

void SphereRenderer::MakeScene() {
	// A ball of overlapping spheres: depth must be right where they intersect.
	static const float palette[5][3] = {{0.55f, 0.55f, 0.58f}, {0.92f, 0.92f, 0.92f}, {0.85f, 0.15f, 0.12f},
	                                    {0.18f, 0.30f, 0.90f}, {0.95f, 0.80f, 0.15f}};
	const int n = 4000;
	uint32_t seed = 12345;
	sceneData_.clear();
	for (int i = 0; i < n; ++i) {
		float x, y, z;
		do {
			x = frand(seed) * 2 - 1; y = frand(seed) * 2 - 1; z = frand(seed) * 2 - 1;
		} while (x * x + y * y + z * z > 1);
		float r = 0.15f + 0.25f * frand(seed);
		const float *c = palette[lcg(seed) % 5];
		const float v[8] = {x * 5.5f, y * 5.5f, z * 5.5f, r, c[0], c[1], c[2], 1.0f};
		sceneData_.insert(sceneData_.end(), v, v + 8);
	}
	count_ = n;
}

bool SphereRenderer::CreateDevice(WGPUSurface surface) {
	surface_ = surface;
	WGPURequestAdapterOptions ao = WGPU_REQUEST_ADAPTER_OPTIONS_INIT;
	ao.compatibleSurface = surface;
	AdapterResult ar;
	WGPURequestAdapterCallbackInfo aci = WGPU_REQUEST_ADAPTER_CALLBACK_INFO_INIT;
	aci.mode = WGPUCallbackMode_AllowSpontaneous;
	aci.callback = OnAdapter;
	aci.userdata1 = &ar;
	wgpuInstanceRequestAdapter(instance_, &ao, aci);
	for (int i = 0; i < 1000 && !ar.done; ++i) wgpuInstanceProcessEvents(instance_);
	if (!ar.adapter) { fprintf(stderr, "no adapter: %s\n", ar.msg.c_str()); return false; }
	adapter_ = ar.adapter;

	WGPUAdapterInfo info = WGPU_ADAPTER_INFO_INIT;
	if (wgpuAdapterGetInfo(adapter_, &info) == WGPUStatus_Success) {
		adapterInfo_ = str(info.device) + " (" + str(info.vendor) + ", backend " + std::to_string(int(info.backendType)) + ")";
		wgpuAdapterInfoFreeMembers(info);
	}

	WGPUDeviceDescriptor dd = WGPU_DEVICE_DESCRIPTOR_INIT;
	dd.uncapturedErrorCallbackInfo.callback = OnError;
	dd.deviceLostCallbackInfo.mode = WGPUCallbackMode_AllowSpontaneous;
	dd.deviceLostCallbackInfo.callback = OnLost;
	DeviceResult dr;
	WGPURequestDeviceCallbackInfo dci = WGPU_REQUEST_DEVICE_CALLBACK_INFO_INIT;
	dci.mode = WGPUCallbackMode_AllowSpontaneous;
	dci.callback = OnDevice;
	dci.userdata1 = &dr;
	wgpuAdapterRequestDevice(adapter_, &dd, dci);
	for (int i = 0; i < 1000 && !dr.done; ++i) wgpuInstanceProcessEvents(instance_);
	if (!dr.device) { fprintf(stderr, "no device: %s\n", dr.msg.c_str()); return false; }
	device_ = dr.device;
	queue_ = wgpuDeviceGetQueue(device_);

	WGPUShaderSourceWGSL wsrc = WGPU_SHADER_SOURCE_WGSL_INIT;
	wsrc.code = sv(kShader);
	WGPUShaderModuleDescriptor smd = WGPU_SHADER_MODULE_DESCRIPTOR_INIT;
	smd.nextInChain = &wsrc.chain;
	smd.label = sv("impostor");
	shader_ = wgpuDeviceCreateShaderModule(device_, &smd);

	WGPUBindGroupLayoutEntry le = WGPU_BIND_GROUP_LAYOUT_ENTRY_INIT;
	le.binding = 0;
	le.visibility = WGPUShaderStage_Vertex | WGPUShaderStage_Fragment;
	le.buffer.type = WGPUBufferBindingType_Uniform;
	le.buffer.minBindingSize = sizeof(Uniforms);
	WGPUBindGroupLayoutDescriptor bld = WGPU_BIND_GROUP_LAYOUT_DESCRIPTOR_INIT;
	bld.entryCount = 1;
	bld.entries = &le;
	bgl_ = wgpuDeviceCreateBindGroupLayout(device_, &bld);
	WGPUPipelineLayoutDescriptor pld = WGPU_PIPELINE_LAYOUT_DESCRIPTOR_INIT;
	pld.bindGroupLayoutCount = 1;
	pld.bindGroupLayouts = &bgl_;
	pl_ = wgpuDeviceCreatePipelineLayout(device_, &pld);

	WGPUBufferDescriptor ud = WGPU_BUFFER_DESCRIPTOR_INIT;
	ud.usage = WGPUBufferUsage_Uniform | WGPUBufferUsage_CopyDst;
	ud.size = sizeof(Uniforms);
	uniform_ = wgpuDeviceCreateBuffer(device_, &ud);
	WGPUBindGroupEntry be = WGPU_BIND_GROUP_ENTRY_INIT;
	be.binding = 0;
	be.buffer = uniform_;
	be.size = sizeof(Uniforms);
	WGPUBindGroupDescriptor bgd = WGPU_BIND_GROUP_DESCRIPTOR_INIT;
	bgd.layout = bgl_;
	bgd.entryCount = 1;
	bgd.entries = &be;
	bindGroup_ = wgpuDeviceCreateBindGroup(device_, &bgd);

	MakeScene();
	WGPUBufferDescriptor idd = WGPU_BUFFER_DESCRIPTOR_INIT;
	idd.usage = WGPUBufferUsage_Vertex | WGPUBufferUsage_CopyDst;
	idd.size = sceneData_.size() * sizeof(float);
	instances_ = wgpuDeviceCreateBuffer(device_, &idd);
	wgpuQueueWriteBuffer(queue_, instances_, 0, sceneData_.data(), idd.size);
	return true;
}

bool SphereRenderer::BuildPipeline(WGPUTextureFormat fmt) {
	if (pipeline_ && pipelineFormat_ == fmt) return true;
	if (pipeline_) { wgpuRenderPipelineRelease(pipeline_); pipeline_ = nullptr; }

	WGPUVertexAttribute attrs[2] = {WGPU_VERTEX_ATTRIBUTE_INIT, WGPU_VERTEX_ATTRIBUTE_INIT};
	attrs[0].format = WGPUVertexFormat_Float32x4; attrs[0].offset = 0;  attrs[0].shaderLocation = 0;
	attrs[1].format = WGPUVertexFormat_Float32x4; attrs[1].offset = 16; attrs[1].shaderLocation = 1;
	WGPUVertexBufferLayout vbl = WGPU_VERTEX_BUFFER_LAYOUT_INIT;
	vbl.stepMode = WGPUVertexStepMode_Instance;
	vbl.arrayStride = 32;
	vbl.attributeCount = 2;
	vbl.attributes = attrs;

	WGPUColorTargetState cts = WGPU_COLOR_TARGET_STATE_INIT;
	cts.format = fmt;
	cts.writeMask = WGPUColorWriteMask_All;
	WGPUFragmentState fs = WGPU_FRAGMENT_STATE_INIT;
	fs.module = shader_;
	fs.entryPoint = sv("fs_main");
	fs.targetCount = 1;
	fs.targets = &cts;
	WGPUDepthStencilState dss = WGPU_DEPTH_STENCIL_STATE_INIT;
	dss.format = WGPUTextureFormat_Depth32Float;
	dss.depthWriteEnabled = WGPUOptionalBool_True;
	dss.depthCompare = WGPUCompareFunction_Less;

	WGPURenderPipelineDescriptor rpd = WGPU_RENDER_PIPELINE_DESCRIPTOR_INIT;
	rpd.label = sv("spheres");
	rpd.layout = pl_;
	rpd.vertex.module = shader_;
	rpd.vertex.entryPoint = sv("vs_main");
	rpd.vertex.bufferCount = 1;
	rpd.vertex.buffers = &vbl;
	rpd.primitive.topology = WGPUPrimitiveTopology_TriangleStrip;
	rpd.primitive.cullMode = WGPUCullMode_None;
	rpd.depthStencil = &dss;
	rpd.multisample.count = 1;
	rpd.multisample.mask = 0xFFFFFFFF;
	rpd.fragment = &fs;
	pipeline_ = wgpuDeviceCreateRenderPipeline(device_, &rpd);
	pipelineFormat_ = fmt;
	return pipeline_ != nullptr;
}

void SphereRenderer::CreateDepth(uint32_t w, uint32_t h) {
	if (depthView_) { wgpuTextureViewRelease(depthView_); depthView_ = nullptr; }
	if (depthTex_) { wgpuTextureDestroy(depthTex_); wgpuTextureRelease(depthTex_); depthTex_ = nullptr; }
	WGPUTextureDescriptor td = WGPU_TEXTURE_DESCRIPTOR_INIT;
	td.usage = WGPUTextureUsage_RenderAttachment;
	td.dimension = WGPUTextureDimension_2D;
	td.size = {w, h, 1};
	td.format = WGPUTextureFormat_Depth32Float;
	depthTex_ = wgpuDeviceCreateTexture(device_, &td);
	depthView_ = wgpuTextureCreateView(depthTex_, nullptr);
	depthW_ = w; depthH_ = h;
}

bool SphereRenderer::ConfigureSurface(uint32_t w, uint32_t h) {
	if (!surface_ || w == 0 || h == 0) return false;
	WGPUSurfaceCapabilities caps = WGPU_SURFACE_CAPABILITIES_INIT;
	if (wgpuSurfaceGetCapabilities(surface_, adapter_, &caps) != WGPUStatus_Success || caps.formatCount == 0) {
		fprintf(stderr, "surface has no capabilities (not realised yet?)\n");
		return false;
	}
	WGPUTextureFormat fmt = caps.formats[0];
	for (size_t i = 0; i < caps.formatCount; ++i)
		if (caps.formats[i] == WGPUTextureFormat_BGRA8UnormSrgb || caps.formats[i] == WGPUTextureFormat_RGBA8UnormSrgb) { fmt = caps.formats[i]; break; }
	wgpuSurfaceCapabilitiesFreeMembers(caps);

	WGPUSurfaceConfiguration sc = WGPU_SURFACE_CONFIGURATION_INIT;
	sc.device = device_;
	sc.format = fmt;
	sc.usage = WGPUTextureUsage_RenderAttachment;
	sc.width = w; sc.height = h;
	sc.presentMode = WGPUPresentMode_Fifo;
	sc.alphaMode = WGPUCompositeAlphaMode_Auto;
	wgpuSurfaceConfigure(surface_, &sc);
	surfaceFormat_ = fmt;
	width_ = w; height_ = h;
	CreateDepth(w, h);
	return BuildPipeline(fmt);
}

void SphereRenderer::EncodePass(WGPUCommandEncoder enc, WGPUTextureView color, WGPUTextureView depth, uint32_t w, uint32_t h) {
	Uniforms u;
	Mat4 proj = perspective(0.6981f, float(w) / float(h), 1.0f, 100.0f);
	Mat4 view = translate(0, 0, -distance_) * rotateX(pitch_) * rotateY(yaw_);
	memcpy(u.proj, proj.m, 64);
	memcpy(u.view, view.m, 64);
	u.light[0] = -0.4f; u.light[1] = 0.6f; u.light[2] = 0.7f; u.light[3] = 0;
	wgpuQueueWriteBuffer(queue_, uniform_, 0, &u, sizeof u);

	WGPURenderPassColorAttachment ca = WGPU_RENDER_PASS_COLOR_ATTACHMENT_INIT;
	ca.view = color;
	ca.loadOp = WGPULoadOp_Clear;
	ca.storeOp = WGPUStoreOp_Store;
	ca.clearValue = {0.02, 0.02, 0.05, 1.0};
	WGPURenderPassDepthStencilAttachment da = WGPU_RENDER_PASS_DEPTH_STENCIL_ATTACHMENT_INIT;
	da.view = depth;
	da.depthLoadOp = WGPULoadOp_Clear;
	da.depthStoreOp = WGPUStoreOp_Store;
	da.depthClearValue = 1.0f;
	WGPURenderPassDescriptor rp = WGPU_RENDER_PASS_DESCRIPTOR_INIT;
	rp.colorAttachmentCount = 1;
	rp.colorAttachments = &ca;
	rp.depthStencilAttachment = &da;
	WGPURenderPassEncoder pass = wgpuCommandEncoderBeginRenderPass(enc, &rp);
	wgpuRenderPassEncoderSetPipeline(pass, pipeline_);
	wgpuRenderPassEncoderSetBindGroup(pass, 0, bindGroup_, 0, nullptr);
	wgpuRenderPassEncoderSetVertexBuffer(pass, 0, instances_, 0, WGPU_WHOLE_SIZE);
	wgpuRenderPassEncoderDraw(pass, 4, uint32_t(count_), 0, 0);
	wgpuRenderPassEncoderEnd(pass);
	wgpuRenderPassEncoderRelease(pass);
}

bool SphereRenderer::RenderFrame() {
	if (!surface_ || !pipeline_) return false;
	WGPUSurfaceTexture st = WGPU_SURFACE_TEXTURE_INIT;
	wgpuSurfaceGetCurrentTexture(surface_, &st);
	if (st.status != WGPUSurfaceGetCurrentTextureStatus_SuccessOptimal &&
	    st.status != WGPUSurfaceGetCurrentTextureStatus_SuccessSuboptimal) {
		if (st.texture) wgpuTextureRelease(st.texture);
		if (st.status == WGPUSurfaceGetCurrentTextureStatus_Outdated || st.status == WGPUSurfaceGetCurrentTextureStatus_Lost)
			ConfigureSurface(width_, height_);
		return false;
	}
	WGPUTextureView view = wgpuTextureCreateView(st.texture, nullptr);
	WGPUCommandEncoderDescriptor ed = WGPU_COMMAND_ENCODER_DESCRIPTOR_INIT;
	WGPUCommandEncoder enc = wgpuDeviceCreateCommandEncoder(device_, &ed);
	EncodePass(enc, view, depthView_, width_, height_);
	WGPUCommandBufferDescriptor cd = WGPU_COMMAND_BUFFER_DESCRIPTOR_INIT;
	WGPUCommandBuffer cb = wgpuCommandEncoderFinish(enc, &cd);
	wgpuQueueSubmit(queue_, 1, &cb);
	wgpuSurfacePresent(surface_);
	wgpuCommandBufferRelease(cb);
	wgpuCommandEncoderRelease(enc);
	wgpuTextureViewRelease(view);
	wgpuTextureRelease(st.texture);
	return true;
}

bool SphereRenderer::RenderOffscreen(uint32_t w, uint32_t h, std::vector<uint8_t> &rgba) {
	const WGPUTextureFormat fmt = WGPUTextureFormat_RGBA8UnormSrgb;
	if (!BuildPipeline(fmt)) return false;
	CreateDepth(w, h);

	WGPUTextureDescriptor td = WGPU_TEXTURE_DESCRIPTOR_INIT;
	td.usage = WGPUTextureUsage_RenderAttachment | WGPUTextureUsage_CopySrc;
	td.dimension = WGPUTextureDimension_2D;
	td.size = {w, h, 1};
	td.format = fmt;
	WGPUTexture tex = wgpuDeviceCreateTexture(device_, &td);
	WGPUTextureView view = wgpuTextureCreateView(tex, nullptr);

	const uint32_t rowBytes = ((w * 4 + 255) / 256) * 256;
	WGPUBufferDescriptor bd = WGPU_BUFFER_DESCRIPTOR_INIT;
	bd.usage = WGPUBufferUsage_MapRead | WGPUBufferUsage_CopyDst;
	bd.size = uint64_t(rowBytes) * h;
	WGPUBuffer buf = wgpuDeviceCreateBuffer(device_, &bd);

	WGPUCommandEncoderDescriptor ed = WGPU_COMMAND_ENCODER_DESCRIPTOR_INIT;
	WGPUCommandEncoder enc = wgpuDeviceCreateCommandEncoder(device_, &ed);
	EncodePass(enc, view, depthView_, w, h);
	WGPUTexelCopyTextureInfo src = WGPU_TEXEL_COPY_TEXTURE_INFO_INIT;
	src.texture = tex;
	WGPUTexelCopyBufferInfo dst = WGPU_TEXEL_COPY_BUFFER_INFO_INIT;
	dst.buffer = buf;
	dst.layout.bytesPerRow = rowBytes;
	dst.layout.rowsPerImage = h;
	WGPUExtent3D ext = {w, h, 1};
	wgpuCommandEncoderCopyTextureToBuffer(enc, &src, &dst, &ext);
	WGPUCommandBufferDescriptor cd = WGPU_COMMAND_BUFFER_DESCRIPTOR_INIT;
	WGPUCommandBuffer cb = wgpuCommandEncoderFinish(enc, &cd);
	wgpuQueueSubmit(queue_, 1, &cb);

	MapResult mr;
	WGPUBufferMapCallbackInfo mci = WGPU_BUFFER_MAP_CALLBACK_INFO_INIT;
	mci.mode = WGPUCallbackMode_AllowSpontaneous;
	mci.callback = OnMap;
	mci.userdata1 = &mr;
	wgpuBufferMapAsync(buf, WGPUMapMode_Read, 0, bd.size, mci);
	for (int i = 0; i < 100000 && !mr.done; ++i) {
		wgpuDevicePoll(device_, true, nullptr);
		wgpuInstanceProcessEvents(instance_);
	}
	bool ok = mr.ok;
	if (ok) {
		const uint8_t *p = static_cast<const uint8_t *>(wgpuBufferGetConstMappedRange(buf, 0, bd.size));
		rgba.resize(size_t(w) * h * 4);
		for (uint32_t y = 0; y < h; ++y) memcpy(&rgba[size_t(y) * w * 4], p + size_t(y) * rowBytes, size_t(w) * 4);
		wgpuBufferUnmap(buf);
	}
	wgpuCommandBufferRelease(cb);
	wgpuCommandEncoderRelease(enc);
	wgpuBufferRelease(buf);
	wgpuTextureViewRelease(view);
	wgpuTextureRelease(tex);
	return ok;
}
