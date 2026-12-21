#pragma once
#include <webgpu/webgpu.h>
#include <cstdint>
#include <string>
#include <vector>

// Everything WebGPU in one place: device setup, the impostor-sphere pipeline,
// swap-chain rendering and offscreen rendering with readback. No wx here.
class SphereRenderer {
public:
	SphereRenderer() = default;
	~SphereRenderer();
	SphereRenderer(const SphereRenderer &) = delete;
	SphereRenderer &operator=(const SphereRenderer &) = delete;

	// Creates the instance. Call CreateDevice afterwards, with the surface (or
	// WGPUSurface{} for offscreen only).
	bool CreateInstance();
	WGPUInstance Instance() const { return instance_; }
	bool CreateDevice(WGPUSurface surface);

	// Builds the pipeline for the target format (surface or Rgba8UnormSrgb).
	bool ConfigureSurface(uint32_t width, uint32_t height);
	// Renders one frame to the surface and presents it. False if the surface
	// was outdated and has been reconfigured (skip this frame).
	bool RenderFrame();
	// Renders one frame to an offscreen texture and reads it back (RGBA8).
	bool RenderOffscreen(uint32_t width, uint32_t height, std::vector<uint8_t> &rgba);

	void SetRotation(float yaw, float pitch) { yaw_ = yaw; pitch_ = pitch; }
	void GetRotation(float &yaw, float &pitch) const { yaw = yaw_; pitch = pitch_; }
	void SetDistance(float d) { distance_ = d; }
	float Distance() const { return distance_; }
	size_t SphereCount() const { return count_; }
	const char *AdapterDescription() const { return adapterInfo_.c_str(); }

private:
	struct Target;
	bool BuildPipeline(WGPUTextureFormat colorFormat);
	void EncodePass(WGPUCommandEncoder enc, WGPUTextureView color, WGPUTextureView depth, uint32_t w, uint32_t h);
	void CreateDepth(uint32_t w, uint32_t h);
	void MakeScene();

	WGPUInstance instance_ = nullptr;
	WGPUSurface surface_ = nullptr;
	WGPUAdapter adapter_ = nullptr;
	WGPUDevice device_ = nullptr;
	WGPUQueue queue_ = nullptr;
	WGPUShaderModule shader_ = nullptr;
	WGPUBindGroupLayout bgl_ = nullptr;
	WGPUPipelineLayout pl_ = nullptr;
	WGPURenderPipeline pipeline_ = nullptr;
	WGPUTextureFormat pipelineFormat_ = WGPUTextureFormat_Undefined;
	WGPUBuffer uniform_ = nullptr;
	WGPUBuffer instances_ = nullptr;
	WGPUBindGroup bindGroup_ = nullptr;
	WGPUTexture depthTex_ = nullptr;
	WGPUTextureView depthView_ = nullptr;
	uint32_t depthW_ = 0, depthH_ = 0;
	WGPUTextureFormat surfaceFormat_ = WGPUTextureFormat_Undefined;
	uint32_t width_ = 0, height_ = 0;
	size_t count_ = 0;
	float yaw_ = 0.4f, pitch_ = 0.3f, distance_ = 18.0f;
	std::string adapterInfo_;
	std::vector<float> sceneData_;
};
