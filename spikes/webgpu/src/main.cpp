// wx frame + child window presenting impostor spheres through wgpu-native.
//   wgpu_spike                       live window, rotate with the mouse
//   wgpu_spike --frames N            live window, present N frames, exit
//   wgpu_spike --screenshot out.png  offscreen frame to a PNG (no window)
#include "Png.h"
#include "Surface.h"
#include "SphereRenderer.h"
#include <wx/wx.h>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>

namespace {
struct Options {
	std::string screenshot;
	int frames = 0; // 0 = run until closed
	int width = 800, height = 600;
};
Options gOpt;
using Clock = std::chrono::steady_clock;
double ms(Clock::time_point a, Clock::time_point b) { return std::chrono::duration<double, std::milli>(b - a).count(); }

int RunScreenshot() {
	SphereRenderer r;
	if (!r.CreateInstance() || !r.CreateDevice(nullptr)) return 2;
	printf("adapter: %s\n", r.AdapterDescription());
	std::vector<uint8_t> px;
	auto t0 = Clock::now();
	if (!r.RenderOffscreen(gOpt.width, gOpt.height, px)) { fprintf(stderr, "render failed\n"); return 3; }
	auto t1 = Clock::now();
	std::vector<uint8_t> px2;
	r.RenderOffscreen(gOpt.width, gOpt.height, px2); // second frame: pipeline is warm
	auto t2 = Clock::now();
	printf("%zu spheres, %dx%d: first frame %.1f ms, second %.1f ms (incl. readback)\n", r.SphereCount(), gOpt.width, gOpt.height, ms(t0, t1), ms(t1, t2));
	if (!WritePng(gOpt.screenshot.c_str(), px.data(), gOpt.width, gOpt.height)) { fprintf(stderr, "cannot write %s\n", gOpt.screenshot.c_str()); return 4; }
	printf("wrote %s\n", gOpt.screenshot.c_str());
	return 0;
}

class Canvas : public wxWindow {
public:
	Canvas(wxWindow *parent) : wxWindow(parent, wxID_ANY, wxDefaultPosition, wxDefaultSize, wxFULL_REPAINT_ON_RESIZE) {
		SetBackgroundStyle(wxBG_STYLE_PAINT);
		Bind(wxEVT_PAINT, &Canvas::OnPaint, this);
		Bind(wxEVT_SIZE, &Canvas::OnSize, this);
		Bind(wxEVT_ERASE_BACKGROUND, [](wxEraseEvent &) {});
		Bind(wxEVT_LEFT_DOWN, &Canvas::OnMouse, this);
		Bind(wxEVT_LEFT_UP, &Canvas::OnMouse, this);
		Bind(wxEVT_MOTION, &Canvas::OnMouse, this);
		Bind(wxEVT_MOUSEWHEEL, &Canvas::OnWheel, this);
	}
	~Canvas() override { delete renderer_; }

	// Called once the frame is shown, so the native window exists.
	bool InitGraphics() {
		renderer_ = new SphereRenderer;
		if (!renderer_->CreateInstance()) return false;
		WGPUSurface s = CreateSurfaceForWindow(renderer_->Instance(), this);
		if (!s) return false;
		if (!renderer_->CreateDevice(s)) return false;
		printf("adapter: %s\n", renderer_->AdapterDescription());
		return Configure();
	}
	bool Ready() const { return ready_; }
	void Draw() {
		if (!ready_) return;
		auto t0 = Clock::now();
		bool ok = renderer_->RenderFrame();
		auto t1 = Clock::now();
		if (ok) { ++drawn_; totalMs_ += ms(t0, t1); }
	}
	int Drawn() const { return drawn_; }
	double AvgMs() const { return drawn_ ? totalMs_ / drawn_ : 0; }
	size_t Spheres() const { return renderer_ ? renderer_->SphereCount() : 0; }

private:
	bool Configure() {
		wxSize sz = GetClientSize() * GetContentScaleFactor();
		if (sz.x <= 0 || sz.y <= 0) return false;
		ready_ = renderer_->ConfigureSurface(sz.x, sz.y);
		return ready_;
	}
	void OnSize(wxSizeEvent &e) {
		e.Skip();
		if (renderer_) Configure();
	}
	void OnPaint(wxPaintEvent &) {
		wxPaintDC dc(this); // validates the region; the content comes from wgpu
		Draw();
	}
	void OnMouse(wxMouseEvent &e) {
		if (e.LeftDown()) { CaptureMouse(); last_ = e.GetPosition(); }
		else if (e.LeftUp()) { if (HasCapture()) ReleaseMouse(); }
		else if (e.Dragging() && e.LeftIsDown() && renderer_) {
			float yaw, pitch;
			renderer_->GetRotation(yaw, pitch);
			wxPoint d = e.GetPosition() - last_;
			renderer_->SetRotation(yaw + d.x * 0.01f, pitch + d.y * 0.01f);
			last_ = e.GetPosition();
			Refresh(false);
		}
	}
	void OnWheel(wxMouseEvent &e) {
		if (!renderer_) return;
		float d = renderer_->Distance() * (e.GetWheelRotation() > 0 ? 0.92f : 1.08f);
		renderer_->SetDistance(d);
		Refresh(false);
	}
	SphereRenderer *renderer_ = nullptr;
	bool ready_ = false;
	wxPoint last_;
	int drawn_ = 0;
	double totalMs_ = 0;
};

class Frame : public wxFrame {
public:
	Frame() : wxFrame(nullptr, wxID_ANY, "wgpu-native sphere spike", wxDefaultPosition, wxSize(gOpt.width, gOpt.height)) {
		canvas_ = new Canvas(this);
		CreateStatusBar();
		SetStatusText("drag to rotate, wheel to zoom");
	}
	Canvas *canvas_;
};

class App : public wxApp {
public:
	bool OnInit() override {
		frame_ = new Frame;
		frame_->Show();
		// The native window exists once the event loop has run the show.
		CallAfter([this] { Start(); });
		return true;
	}
	int exitCode_ = 0;

private:
	void Start() {
		if (!frame_->canvas_->InitGraphics()) {
			fprintf(stderr, "graphics init failed\n");
			exitCode_ = 2;
			frame_->Close();
			return;
		}
		frame_->canvas_->Refresh(false);
		if (gOpt.frames > 0) {
			timer_.Bind(wxEVT_TIMER, [this](wxTimerEvent &) { Tick(); });
			timer_.Start(5);
		}
	}
	void Tick() {
		Canvas *c = frame_->canvas_;
		if (c->Drawn() == gOpt.frames / 2 && !resized_) { // exercise the resize path
			resized_ = true;
			frame_->SetSize(640, 480);
		}
		c->Draw();
		if (c->Drawn() >= gOpt.frames) {
			timer_.Stop();
			if (!getenv("MMP_SPIKE_HOLD")) Finish();
			else { printf("%d frames presented, holding\n", c->Drawn()); }
		}
	}
	void Finish() {
		Canvas *c = frame_->canvas_;
		printf("%zu spheres, %d frames presented to the window, avg %.2f ms/frame (CPU, incl. present), final canvas %dx%d\n", c->Spheres(), c->Drawn(), c->AvgMs(), c->GetClientSize().x, c->GetClientSize().y);
		frame_->Close();
	}
	Frame *frame_ = nullptr;
	wxTimer timer_;
	bool resized_ = false;
};
} // namespace

wxIMPLEMENT_APP_NO_MAIN(App);

int main(int argc, char **argv) {
	for (int i = 1; i < argc; ++i) {
		if (!strcmp(argv[i], "--screenshot") && i + 1 < argc) gOpt.screenshot = argv[++i];
		else if (!strcmp(argv[i], "--frames") && i + 1 < argc) gOpt.frames = atoi(argv[++i]);
		else if (!strcmp(argv[i], "--size") && i + 1 < argc) sscanf(argv[++i], "%dx%d", &gOpt.width, &gOpt.height);
		else { fprintf(stderr, "usage: %s [--screenshot out.png] [--frames N] [--size WxH]\n", argv[0]); return 1; }
	}
	if (!gOpt.screenshot.empty()) return RunScreenshot();
	return wxEntry(argc, argv);
}
