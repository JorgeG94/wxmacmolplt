/*
 * (c) 2005-2006 Iowa State University
 *     see the LICENSE file in the top level directory
 */

/***************************************
 * main.cpp  
***************************************/

#include "Globals.h"
#include "mmp_gl.h"
#include "main.h"
#include "Prefs.h"
#include "setPreference.h"
#include "aboutwxmacmolplt.h"
#include <wx/cmdline.h>
#include <wx/filename.h>
#include <wx/image.h>
#include <wx/splash.h>
#include <wx/config.h>
#include <wx/stdpaths.h>
#include <locale.h>
#include <sstream>
#include <iostream>
#include <algorithm>
#include <map>
#include <string>
#include <vector>

#include "glf.h"
#include "GLTextRenderer.h"
#include "build_palette.h"
#include "GoldenDump.h"
#include "ScenePick.h"
#include "WxCoreConvert.h"
#include "ProgressDialog.h"
#include "SurfaceTypes.h"

//The global preferences settings
extern WinPrefs *  gPreferences, * gPrefDefaults;	// MMPPrefs.cpp
extern WindowData	gWindowDefault;

BuilderInterface * BuilderTool;

int glf_initialized = 0;

bool gGoldenDumpMode = false;
static wxString gGoldenInput, gGoldenOutput;
static int gGoldenExitCode = 1;
bool gRenderImageMode = false;
static wxString gRenderInput, gRenderStyle, gRenderOutput;
static int gRenderWidth = 800;
static int gRenderHeight = 600;
static int gRenderExitCode = 1;
// --pick-compare is a render mode (gRenderImageMode is set too): same default
// preferences, same window handling.
static bool gPickCompareMode = false;
static wxString gPickInput, gPickStyle;
static int gPickWidth = 800;
static int gPickHeight = 600;
static int gPickStep = 4;
static long gPickMaxDisagreements = -1;

#ifdef __WXMAC__
void MacIgnoreSavedWindowState(void);	// MacHeadless.mm
#endif

/**
 * Opens gGoldenInput through the normal OpenFile path in a window that is
 * never shown, and writes a GoldenDump of the result to gGoldenOutput.
 * Messages go to stderr instead of dialogs. Uses default preferences only,
 * so results don't depend on the user's settings.
 */
static int RunGoldenDump(std::list<MolDisplayWin *> & windows) {
	MolDisplayWin * win = new MolDisplayWin(gGoldenInput);
	windows.push_back(win);
	long result = win->OpenFile(gGoldenInput);

	FILE * out = fopen(gGoldenOutput.mb_str(wxConvUTF8), "w");
	if (!out) {
		fprintf(stderr, "golden-dump: cannot write %s\n",
				(const char *) gGoldenOutput.mb_str(wxConvUTF8));
		return 3;
	}
	GoldenDump::Write(out, result, win);
	fclose(out);
	return (result > 0) ? 0 : 2;
}

/// The grid size used for rendered surfaces: small enough to compute in
/// seconds, large enough to show a smooth surface.
static const long kRenderSurfaceGridPoints = 40;

/// Adds an orbital surface (the HOMO of the first orbital set) to the current
/// frame. Returns the surface, owned by the frame, or NULL without orbitals.
template <class SurfaceT>
static SurfaceT * AddOrbitalSurface(MoleculeData * data, WinPrefs * prefs, bool beta) {
	Frame * frame = data ? data->GetCurrentFramePtr() : NULL;
	const std::vector<OrbitalRec *> * orbSets = frame ? frame->GetOrbitalSetVector() : NULL;
	if (!orbSets || orbSets->empty() || !data->GetBasisSet()) return NULL;
	const OrbitalRec * orbs = (*orbSets)[0];
	const long homo = (beta ? orbs->NumOccupiedBetaOrbs : orbs->NumOccupiedAlphaOrbs) - 1;
	if (homo < 0) return NULL;
	SurfaceT * surface = new SurfaceT(prefs);
	surface->SetTargetSet(0);
	surface->SetTargetOrb(homo);
	surface->UseBetaSet(beta);
	surface->SetNumGridPoints(kRenderSurfaceGridPoints);
	surface->SetVisibility(true);
	frame->AppendSurface(surface);
	return surface;
}

static bool ApplyBaseRenderStyle(MolDisplayWin * win, const wxString & style) {
	WinPrefs * prefs = win->GetPrefs();
	MoleculeData * data = win->GetData();
	const wxString value = style.Lower();

	prefs->UseStereo(false);
	prefs->ShowSymmetryOperators(false);

	// "hbonds" draws exactly like "default"; it is a separate name only so that
	// the render test runner can allow a 1-pixel shift for the exam30 image.
	if (value == "default" || value == "hbonds" || value == "ballstick" || value == "ball-and-stick") {
		prefs->DrawWireFrame(false);
		prefs->ShowAtomicSymbolLabels(false);
		prefs->ShowAtomNumberLabels(false);
	} else if (value == "wireframe") {
		prefs->DrawWireFrame(true);
		prefs->ShowAtomicSymbolLabels(false);
		prefs->ShowAtomNumberLabels(false);
	} else if (value == "labels") {
		prefs->DrawWireFrame(false);
		prefs->ShowAtomicSymbolLabels(true);
		prefs->ShowAtomNumberLabels(true);
	} else if (value == "vibration") {
		prefs->DrawWireFrame(false);
		prefs->ShowAtomicSymbolLabels(false);
		prefs->ShowAtomNumberLabels(false);
		prefs->DisplayGradient(false);
		// Show the arrows of the last normal mode (the highest frequency).
		Frame * frame = data ? data->GetCurrentFramePtr() : NULL;
		VibRec * vibrations = frame ? frame->GetFrequencies() : NULL;
		if (!vibrations || vibrations->GetNumModes() < 1) {
			fprintf(stderr, "render-image: style 'vibration' needs normal modes\n");
			return false;
		}
		vibrations->CurrentMode = vibrations->GetNumModes() - 1;
		data->SetDrawMode(true);
	} else if (value == "highlight") {
		// Atoms 0 and 1 selected with highlighting on: the others are subdued.
		prefs->DrawWireFrame(false);
		prefs->ShowAtomicSymbolLabels(false);
		prefs->ShowAtomNumberLabels(false);
		Frame * frame = data ? data->GetCurrentFramePtr() : NULL;
		if (!frame || frame->GetNumAtoms() < 3) {
			fprintf(stderr, "render-image: style 'highlight' needs three atoms\n");
			return false;
		}
		frame->SetAtomSelection(0, true);
		frame->SetAtomSelection(1, true);
		win->SetHighliteMode(true);
	} else if (value == "symmetry-edit") {
		// Symmetry editing on, through the menu handler. The symmetry unique
		// atoms are those GenerateSymmetryUniqueAtoms finds for the file's
		// point group; the others are drawn as ghosts.
		prefs->DrawWireFrame(false);
		prefs->ShowAtomicSymbolLabels(false);
		prefs->ShowAtomNumberLabels(false);
		if (!data || !data->GenerateSymmetryUniqueAtoms(0.1)) {
			fprintf(stderr, "render-image: style 'symmetry-edit' needs a point group\n");
			return false;
		}
		wxCommandEvent event;
		win->menuBuilderSymmetryEdit(event);
	} else if (value == "bond-sites") {
		// The builder's edit mode with its bonding sites shown. A lone carbon
		// is added beside the molecule, since a complete molecule has no free
		// sites.
		prefs->DrawWireFrame(false);
		prefs->ShowAtomicSymbolLabels(false);
		prefs->ShowAtomNumberLabels(false);
		if (!data || !data->GetCurrentFramePtr()) {
			fprintf(stderr, "render-image: style 'bond-sites' needs a molecule\n");
			return false;
		}
		data->NewAtom(6, CPoint3D(1.3f, 0.0f, 0.0f));
		// The window is in edit mode when the toolbar's edit tool is on; send
		// the event the toolbar would.
		wxCommandEvent showToolbar;
		showToolbar.SetInt(1);
		win->menuBuilderShowToolbar(showToolbar);
		wxCommandEvent chooseEdit(wxEVT_TOOL, MMP_TOOL_HAND);
		win->GetEventHandler()->ProcessEvent(chooseEdit);
	} else if (value == "gradient") {
		prefs->DrawWireFrame(false);
		prefs->ShowAtomicSymbolLabels(false);
		prefs->ShowAtomNumberLabels(false);
		prefs->DisplayGradient(true);
		prefs->InvertGradient(false);
		if (data) data->SetDrawMode(false);
	} else if (value == "surface-solid" || value == "surface-wire" ||
			   value == "surface-transparent") {
		prefs->DrawWireFrame(false);
		Frame * frame = data ? data->GetCurrentFramePtr() : NULL;
		if (frame) {
			for (long i = 0; i < frame->GetNumSurfaces(); i++) {
				Surface * surface = frame->GetSurface(i);
				if (!surface) continue;
				if (Surf3DBase * surface3d = dynamic_cast<Surf3DBase *>(surface)) {
					if (value == "surface-wire") {
						surface3d->SolidSurface(false);
						surface3d->SetTransparency(0);
					} else if (value == "surface-transparent") {
						surface3d->SolidSurface(true);
						surface3d->SetTransparency(50);
					} else {
						surface3d->SolidSurface(true);
						surface3d->SetTransparency(0);
					}
				}
			}
		}
	} else if (value == "orbital-solid" || value == "orbital-wire" ||
			   value == "orbital-transparent" || value == "orbital-beta") {
		// The HOMO of the first orbital set as a 3D surface.
		prefs->DrawWireFrame(false);
		Orb3DSurface * surface = AddOrbitalSurface<Orb3DSurface>(data, prefs, value == "orbital-beta");
		if (!surface) {
			fprintf(stderr, "render-image: style '%s' needs orbitals\n",
					(const char *) style.mb_str(wxConvUTF8));
			return false;
		}
		surface->SolidSurface(value != "orbital-wire");
		surface->SetTransparency(value == "orbital-transparent" ? 50 : 0);
		surface->Update(data);
	} else if (value == "density-mep") {
		// Total electron density, coloured by the electrostatic potential.
		prefs->DrawWireFrame(false);
		if (!data || !data->TotalDensityPossible() || !data->MEPCalculationPossible()) {
			fprintf(stderr, "render-image: style 'density-mep' needs orbitals and a basis set\n");
			return false;
		}
		TEDensity3DSurface * surface = new TEDensity3DSurface(prefs);
		surface->SetNumGridPoints(kRenderSurfaceGridPoints);
		surface->SetColorByValue(true);
		surface->SolidSurface(true);
		surface->SetVisibility(true);
		data->GetCurrentFramePtr()->AppendSurface(surface);
		surface->Update(data);
	} else if (value == "orbital-2d") {
		// Contours of the HOMO in the plane of the screen.
		prefs->DrawWireFrame(false);
		Orb2DSurface * surface = AddOrbitalSurface<Orb2DSurface>(data, prefs, false);
		if (!surface) {
			fprintf(stderr, "render-image: style 'orbital-2d' needs orbitals\n");
			return false;
		}
		surface->Update(data);
	} else if (value == "orbital-2d-dashed" || value == "orbital-2d-wide") {
		// The same contours with the negative ones dashed, or drawn as
		// cylinders (the "cylinders for lines" preference).
		prefs->DrawWireFrame(false);
		Orb2DSurface * surface = AddOrbitalSurface<Orb2DSurface>(data, prefs, false);
		if (!surface) {
			fprintf(stderr, "render-image: style '%s' needs orbitals\n",
					(const char *) style.mb_str(wxConvUTF8));
			return false;
		}
		if (value == "orbital-2d-dashed") surface->SetDashLine(true);
		else prefs->CylindersForLines(true);
		surface->Update(data);
	} else if (value == "density-1d") {
		// Total electron density along the line through the first two atoms.
		prefs->DrawWireFrame(false);
		Frame * frame = data ? data->GetCurrentFramePtr() : NULL;
		if (!frame || frame->GetNumAtoms() < 2 || !data->TotalDensityPossible()) {
			fprintf(stderr, "render-image: style 'density-1d' needs two atoms and orbitals\n");
			return false;
		}
		TEDensity1DSurface * surface = new TEDensity1DSurface(prefs);
		surface->SetNumGridPoints(kRenderSurfaceGridPoints);
		frame->GetAtomPosition(0, surface->Start);
		frame->GetAtomPosition(1, surface->End);
		surface->SetVisibility(true);
		frame->AppendSurface(surface);
		surface->Update(data);
	} else {
		fprintf(stderr, "render-image: unknown style '%s'\n",
				(const char *) style.mb_str(wxConvUTF8));
		return false;
	}
	return true;
}

/// A style name, optionally followed by modifiers:
///   +wireframe  the style drawn with wireframe atoms (so what is only drawn
///               over an atom, as labels and the handles of a 1D surface
///               are, can be picked without the atom in the way);
///   +rotated    the molecule turned to its principal axes, so the view is
///               not the default one.
static bool ApplyRenderStyle(MolDisplayWin * win, const wxString & style) {
	wxString name = style;
	bool wireframe = false, rotated = false;
	for (;;) {
		const wxString lower = name.Lower();
		if (lower.EndsWith("+wireframe")) {
			wireframe = true;
			name = name.Left(name.length() - 10);
		} else if (lower.EndsWith("+rotated")) {
			rotated = true;
			name = name.Left(name.length() - 8);
		} else {
			break;
		}
	}
	if (!ApplyBaseRenderStyle(win, name)) return false;
	if (wireframe) win->GetPrefs()->DrawWireFrame(true);
	if (rotated) {
		win->GetData()->RotateToPrincipleOrientation(win->GetPrefs());
	}
	return true;
}

/**
 * Opens `input`, applies the render style and shows the window, as the
 * headless render modes need (a GL context can only be made current on a
 * window that is shown: wxGTK asserts, and its assert dialog then waits
 * forever). Returns the window, or NULL after saying why on stderr; `failure`
 * is then the exit code.
 */
static MolDisplayWin * OpenShownForRender(std::list<MolDisplayWin *> & windows,
										  const wxString & input, const wxString & style,
										  const char * mode, int & failure) {
	MolDisplayWin * win = new MolDisplayWin(input);
	windows.push_back(win);
	long result = win->OpenFile(input);
	if (result <= 0) {
		fprintf(stderr, "%s: cannot open %s\n", mode, (const char *) input.mb_str(wxConvUTF8));
		failure = 2;
		return NULL;
	}
	if (!ApplyRenderStyle(win, style)) {
		failure = 3;
		return NULL;
	}
	win->Show();
	for (int i = 0; i < 100 && !win->GetCanvas()->IsShownOnScreen(); i++) {
		wxYield();
		wxMilliSleep(10);
	}
	wxYield();
	if (!win->GetCanvas()->IsShownOnScreen()) {
		fprintf(stderr, "%s: the window could not be shown\n", mode);
		failure = 4;
		return NULL;
	}
	return win;
}

static int RunRenderImage(std::list<MolDisplayWin *> & windows) {
	int failure = 0;
	// The image itself is drawn offscreen at the requested size.
	MolDisplayWin * win = OpenShownForRender(windows, gRenderInput, gRenderStyle,
											 "render-image", failure);
	if (!win) return failure;
	wxImage image = win->GetCanvas()->getImage(gRenderWidth, gRenderHeight);
	if (!image.IsOk()) {
		fprintf(stderr, "render-image: cannot render %s\n",
				(const char *) gRenderInput.mb_str(wxConvUTF8));
		return 4;
	}
	if (!image.SaveFile(gRenderOutput, wxBITMAP_TYPE_PNG)) {
		fprintf(stderr, "render-image: cannot write %s\n",
				(const char *) gRenderOutput.mb_str(wxConvUTF8));
		return 5;
	}
	return 0;
}

static std::string DescribePick(const ScenePickId & id) {
	char text[64];
	switch (id.kind) {
		case ScenePickId::Kind::None: return "none";
		case ScenePickId::Kind::Atom: snprintf(text, sizeof(text), "atom %u", id.index); break;
		case ScenePickId::Kind::Bond: snprintf(text, sizeof(text), "bond %u", id.index); break;
		case ScenePickId::Kind::Annotation:
			snprintf(text, sizeof(text), "annotation %u", id.index);
			break;
		case ScenePickId::Kind::Surface:
			snprintf(text, sizeof(text), "handle %u.%u", id.index, id.part);
			break;
		case ScenePickId::Kind::BondSite:
			snprintf(text, sizeof(text), "site %u.%u", id.index, id.part);
			break;
	}
	return text;
}

static const char * PickKindName(const ScenePickId & id) {
	switch (id.kind) {
		case ScenePickId::Kind::None: return "none";
		case ScenePickId::Kind::Atom: return "atom";
		case ScenePickId::Kind::Bond: return "bond";
		case ScenePickId::Kind::Annotation: return "annotation";
		case ScenePickId::Kind::Surface: return "handle";
		case ScenePickId::Kind::BondSite: return "site";
	}
	return "none";
}

/**
 * Picks at every `step`th pixel of a window of gPickWidth x gPickHeight with
 * the GL_SELECT pass and with the CPU picker, and reports where they differ.
 * A difference is "near" when the other picker finds the same answer within
 * 1 to 3 pixels (a silhouette, where the two shapes differ by a pixel or so),
 * otherwise further. Exits 0, or 6 when a maximum was given and there are more
 * differences than that or any is further than 1 pixel.
 */
static int RunPickCompare(std::list<MolDisplayWin *> & windows) {
	int failure = 0;
	MolDisplayWin * win = OpenShownForRender(windows, gPickInput, gPickStyle,
											 "pick-compare", failure);
	if (!win) return failure;
	MpGLCanvas * canvas = win->GetCanvas();
	// Draw once as the renderer does, so display lists and the scene exist.
	if (!canvas->getImage(gPickWidth, gPickHeight).IsOk()) {
		fprintf(stderr, "pick-compare: cannot render %s\n",
				(const char *) gPickInput.mb_str(wxConvUTF8));
		return 4;
	}
	canvas->PrepareToPick();

	const int width = gPickWidth, height = gPickHeight;
	const auto gl = [&](int x, int y) {return canvas->PickWithGL(x, y, width, height);};
	const auto cpu = [&](float x, float y) {return canvas->PickWithCPU(x, y, width, height);};

	long points = 0, bothNone = 0, agree = 0, disagree = 0;
	long footprint = 0, nearCount[3] = {0, 0, 0}, farCount = 0;
	std::map<std::string, long> classes, agreed;
	std::vector<std::string> lines;
	for (int y = 0; y < height; y += gPickStep) {
		for (int x = 0; x < width; x += gPickStep) {
			points++;
			const ScenePickId fromGL = gl(x, y);
			const ScenePickId fromCPU = cpu(x, y);
			if (fromGL == fromCPU) {
				if (fromGL.IsNone()) bothNone++;
				else {
					agree++;
					agreed[PickKindName(fromGL)]++;
				}
				continue;
			}
			disagree++;
			// GL_SELECT reports what touches the pixel's whole square; the CPU
			// picker casts one ray through its centre. A difference the
			// square's corners explain is "footprint".
			bool inFootprint = false;
			for (int corner = 0; corner < 4 && !inFootprint && !fromGL.IsNone(); corner++) {
				inFootprint = cpu(x + ((corner & 1) ? 0.5f : -0.5f),
								  y + ((corner & 2) ? 0.5f : -0.5f)) == fromGL;
			}
			// How far must one look for the other picker's answer?
			int distance = 0;
			for (int d = 1; d <= 3 && !distance; d++) {
				for (int dy = -d; dy <= d && !distance; dy++) {
					for (int dx = -d; dx <= d && !distance; dx++) {
						if (std::max(abs(dx), abs(dy)) != d) continue;
						if (gl(x + dx, y + dy) == fromCPU || cpu(x + dx, y + dy) == fromGL)
							distance = d;
					}
				}
			}
			if (inFootprint) footprint++;
			if (distance) nearCount[distance - 1]++;
			else farCount++;
			std::string name = std::string("gl ") + PickKindName(fromGL) + ", cpu " +
							   PickKindName(fromCPU);
			if (fromGL.kind == fromCPU.kind && !fromGL.IsNone()) name += " (other index)";
			classes[name]++;
			char line[160];
			snprintf(line, sizeof(line), "  (%d,%d): gl=%s cpu=%s %s", x, y,
					 DescribePick(fromGL).c_str(), DescribePick(fromCPU).c_str(),
					 distance ? ("near " + std::to_string(distance)).c_str() : "further");
			lines.push_back(line);
			if (inFootprint) lines.back() += " (the pixel's footprint)";
		}
	}
	printf("pick-compare %s %s %dx%d step %d: %ld points\n",
		   (const char *) gPickInput.mb_str(wxConvUTF8),
		   (const char *) gPickStyle.mb_str(wxConvUTF8), width, height, gPickStep, points);
	printf("  both none: %ld\n  agree on a hit: %ld\n", bothNone, agree);
	for (const auto & entry : agreed) printf("    %s: %ld\n", entry.first.c_str(), entry.second);
	printf("  disagree: %ld (the other picker has the answer within 1 pixel: %ld, "
		   "2: %ld, 3: %ld, further: %ld; explained by the pixel's footprint: %ld)\n",
		   disagree, nearCount[0], nearCount[1], nearCount[2], farCount, footprint);
	for (const auto & entry : classes) printf("  %s: %ld\n", entry.first.c_str(), entry.second);
	for (const std::string & line : lines) printf("%s\n", line.c_str());
	if (gPickMaxDisagreements >= 0 &&
		(disagree > gPickMaxDisagreements || disagree > nearCount[0])) {
		fprintf(stderr, "pick-compare: %ld disagreements (%ld beyond 1 pixel), at most %ld "
				"allowed and none beyond 1 pixel\n", disagree, disagree - nearCount[0],
				gPickMaxDisagreements);
		return 6;
	}
	return 0;
}

static const wxCmdLineEntryDesc g_cmdLineDesc[] = { 
	{ wxCMD_LINE_SWITCH, "h", "help",
		"displays help on the command line parameters" },
	{ wxCMD_LINE_SWITCH, "v", "version", "print version" },
	{ wxCMD_LINE_OPTION, "b", "batch", "export POV-Ray scene", wxCMD_LINE_VAL_STRING},
	{ wxCMD_LINE_PARAM, NULL, NULL, "input file",
		wxCMD_LINE_VAL_STRING, wxCMD_LINE_PARAM_OPTIONAL | wxCMD_LINE_PARAM_MULTIPLE },
	{ wxCMD_LINE_NONE }
};

#ifndef __WXMSW__
MpApp& wxGetApp() {
	return *wx_static_cast(MpApp*, wxApp::GetInstance());
}
#endif

/// Core messages go to the wx log, which shows them in a dialog with the
/// option of viewing and saving the complete log (stderr when headless).
static void WxMessageSink(MessageLevel level, const char * message) {
	wxString str = wxString::FromUTF8(message);
	if (level == kMessageWarning) wxLogWarning("%s", str);
	else wxLogMessage("%s", str);
}

static bool WxAskYesNo(const char * question) {
	return wxMessageBox(wxString::FromUTF8(question), wxT(""), wxYES_NO | wxICON_QUESTION) == wxYES;
}

static std::string WxChooseFileToOpen(const char * prompt) {
	wxString path = wxFileSelector(wxString::FromUTF8(prompt));
	return std::string(path.mb_str(wxConvUTF8));
}

void ValidateRectOnDisplays(wxRect & testRect);	// MolDisplayWin.cpp

std::string DefaultPrefsPath(void) {
	wxString path = wxStandardPaths::Get().GetResourcesDir() + wxT("/MacMolPlt.Prefs.xml");
	return std::string(path.mb_str(wxConvUTF8));
}

std::string UserPrefsPath(void) {
	wxString path = wxStandardPaths::Get().GetUserConfigDir();
#if defined(__WXMAC__) || defined(__WXMSW__)
	path += wxT("/MacMolPlt.Prefs.xml");
#else
	//The standard unix path is the user's home dir. Thus the file should be "hidden".
	path += wxT("/.MacMolPlt.Prefs.xml");
#endif
	return std::string(path.mb_str(wxConvUTF8));
}

bool MpApp::OnInit() {
	// Headless runs report messages on stderr, never in dialogs.
	if (gGoldenDumpMode || gRenderImageMode) delete wxLog::SetActiveTarget(new wxLogStderr);
	m_InstanceChecker = NULL;
	gPrefDlg = NULL;
	SetMessageSink(WxMessageSink);
	// Interactive pieces of the core (progress, questions, fitting saved
	// window positions to the displays) use the UI, except when headless.
	if (!gGoldenDumpMode && !gRenderImageMode) {
		Progress::SetFactory([]() -> Progress * { return new ProgressDialog; });
		SetQuestionHandlers(WxAskYesNo, WxChooseFileToOpen);
		WindowData::RectValidator = [](WindowRect & r) {
			wxRect w = ToWx(r);
			ValidateRectOnDisplays(w);
			r = FromWx(w);
		};
	}
#ifdef __WXMAC__
	menuHolder = NULL;
#endif
	wxSplashScreen * splash = NULL;

	wxStandardPathsBase& gStdPaths = wxStandardPaths::Get();
#ifdef __LINUX__
	//It has become apparent that wx is not determining the install prefix
	//correctly on linux. So set it here as a workaround
	// Ok I don't know how else to get the wxStandardPaths class?
	//Tested on Debian with both wx 2.8 and 3.0, this did not seem to be needed.
	//Need to test with rpms and then relocate an rpm to see if it succeeds.
//	wxStandardPaths * paths = (wxStandardPaths * ) &gStdPaths;
//	if (strcmp(INSTALL_PREFIX, "NONE"))
//		paths->SetInstallPrefix(wxString(INSTALL_PREFIX,wxConvUTF8));
//	else
//		paths->SetInstallPrefix(wxString("/usr/local",wxConvUTF8));
#endif
#ifdef __FORCE_SINGLE_INSTANCE__
#ifndef __WXMAC__
    const wxString appName = wxString::Format(wxT("wxmacmolplt-%s"), wxGetUserId().c_str());
    m_InstanceChecker = new wxSingleInstanceChecker();
	
    if(m_InstanceChecker->Create(appName) == true) {
        if(m_InstanceChecker->IsAnotherRunning()) {
            // TODO:  Open a new window in the existing instance instead
            wxMessageDialog *msg = new wxMessageDialog(NULL, wxT("wxMacMolPlt is already running.  Please close it before attempting to start it again."), wxT("Error"), wxOK | wxSTAY_ON_TOP | wxICON_EXCLAMATION);
            msg->ShowModal();
            delete msg;
            return false;
        }
    }
    else {
        wxMessageDialog *msg = new wxMessageDialog(NULL, wxT("wxMacMolPlt was unable to check for other running instances.  Click OK to continue anyway, or click Cancel to exit."), wxT("Warning"), wxOK | wxCANCEL | wxSTAY_ON_TOP | wxICON_EXCLAMATION);
        int result = msg->ShowModal();
        delete msg;
        if(result == wxID_CANCEL) {
            return false;
        }
    }
#endif
#endif
	
	//Set the numerical locale to "C" throughout
	setlocale(LC_NUMERIC, "C");
	
	gPreferences = new WinPrefs;
	gPrefDefaults = new WinPrefs;

	// Now read in the users preferences file from the system:preferences folder if present
	gPrefDefaults->ReadDefaultPrefs(DefaultPrefsPath());
	*gPreferences = *gPrefDefaults;
	//attempt to read new xml pref file
	if (!gGoldenDumpMode && !gRenderImageMode) gPreferences->ReadUserPrefs(UserPrefsPath());

	BuilderTool = new BuilderInterface;

    // Parse command line 
	wxString cmdFilename; 
	wxCmdLineParser cmdParser(g_cmdLineDesc, argc, argv); 
	cmdParser.SetLogo(wxT("MacMolPlt usage includes opening one or more files for display or specifying\n")
					  wxT("a single file for batch conversion to a POV file. The remaining options are\n")
					  wxT("given by themselves."));
	int res;
	{ 
		wxLogNull log; 
		// Pass false to suppress auto Usage() message 
		res = cmdParser.Parse(false); 
	}
	// These are left here just in case. Any calls with flags should be redirected to the noGUI version of
	// apps onInit call.

	// Check if the user asked for command-line help 
	if (res == -1 || res > 0 || cmdParser.Found(wxT("h"))) 
	{ 
		cmdParser.Usage(); 
		return false; 
	} 
	// Check if the user asked for the version 
	if (cmdParser.Found(wxT("v"))) 
	{ 
#ifndef __WXMSW__ 
		wxLog::SetActiveTarget(new wxLogStderr);
#endif 
		wxString msg; 
		wxString date(wxString::FromAscii(__DATE__)); 
		msg.Printf(wxT("wxMacMolPlt, (c) Iowa State University, 2006-2012 ")
					   wxT("Version %s, "), wxT(wxMacMolPlt_VERSION));
		msg += date;
		wxLogMessage(msg); 
		return false; 
	} 

	// GLF needs to be initialized before any fonts are loaded.  The fonts
	// are loaded in the GL canvas since the display lists need to be loaded
	// in the right contexts.
	glfInit();
	glf_initialized = 1;
	wxString vector_font;
	wxString pathname = gStdPaths.GetResourcesDir();
	vector_font = pathname + wxT("/arial1.glf");
	if (glfLoadFont(vector_font.mb_str(wxConvUTF8)) < 0) {
		std::ostringstream buf;
		buf << "Warning: font file not found! This probably means wxmacmolplt is not "
			   "properly installed. Looking for " << vector_font.mb_str(wxConvUTF8);
		MessageAlert(buf.str().c_str());
		glfClose();
		glf_initialized = 0;
	}
	
	// Text is drawn from glyph atlases built from this TrueType font.
	try {
		GLTextRenderer::LoadFont(
			(pathname + wxT("/DejaVuSans.ttf")).ToStdString(wxConvUTF8));
	} catch (const std::exception & error) {
		std::ostringstream buf;
		buf << "Warning: font file not found! This probably means wxmacmolplt is not "
			   "properly installed. " << error.what();
		MessageAlert(buf.str().c_str());
	}

    // Initialize image handlers so we can save the PNG format and such.
    wxInitAllImageHandlers();

	if (gGoldenDumpMode) {
		gGoldenExitCode = RunGoldenDump(MolWinList);
		return true;	// OnRun returns the exit code without entering the event loop
	}
	if (gRenderImageMode) {
		gRenderExitCode = gPickCompareMode ? RunPickCompare(MolWinList)
										   : RunRenderImage(MolWinList);
		return true;
	}
	
	// Check for a project filename 
	if (cmdParser.GetParamCount() > 0) {
		//Interesingly it appears OS X is grabbing the command line file arguements and issuing
		//Open file apple events for them. That duplicates this code so deactivate it for OS X.
#ifndef __WXMAC__
		for (int i = 0; i < cmdParser.GetParamCount(); ++i) {
			cmdFilename = cmdParser.GetParam(i); 
			// Under Windows when invoking via a document 
			// in Explorer, we are passed the short form. 
			// So normalize and make the long form. 
			wxFileName fName(cmdFilename); 
			fName.Normalize(wxPATH_NORM_LONG|wxPATH_NORM_DOTS| 
							wxPATH_NORM_TILDE|wxPATH_NORM_ABSOLUTE); 
			cmdFilename = fName.GetFullPath();
			if (cmdFilename.length() > 0) {
				MolDisplayWin * temp = new MolDisplayWin(cmdFilename);
				MolWinList.push_back(temp);
				long r = temp->OpenFile(cmdFilename);
				if (r>0) temp->Show();
			}
		}
#endif
	} else {
		// Throw up a simple splash screen
		// In theory the wx Splashscreen can be a fire and forget window that will simply destroy
		// itself after a timeout. However, at least on the Mac you have to make sure that you don't
		// try to throw up any other modal dialogs while it's active. It's easy enough to detect the
		// presence of the window, but I can't seem to find a way to block and allow it to close on
		// it's own. The most straight forward workaround appears to be to explicitly track it in this
		// routine and destroy it before exiting this routine.
		
		// Avoid throwing up the splash screen when opening a file since that can generate other
		// modal dialogs.
		
		wxBitmap sp_bitmap;
		if (sp_bitmap.LoadFile(pathname + wxT("/splash.jpg"), wxBITMAP_TYPE_JPEG)) {
			splash = new wxSplashScreen(sp_bitmap, wxSPLASH_CENTRE_ON_SCREEN|wxSPLASH_TIMEOUT, 6000,
										NULL, -1, wxDefaultPosition, wxDefaultSize,
										wxBORDER_SIMPLE|wxSTAY_ON_TOP);
		}
	}
	
    // I think the following is appropriate.
	// On Macs the app continues to run without any windows open, but Linux and Windows exit
#ifdef __WXMAC__
	wxPoint p(-100,-100);
	wxSize s(10,10);
	menuHolder = new macMenuWinPlaceholder(wxT(""), p, s);
	menuHolder->Show(false);
	if (MolWinList.size()<=0){
		MolDisplayWin * temp = new MolDisplayWin(wxT("Untitled"));
		temp->Show();
		MolWinList.push_back(temp);
	} else menuHolder->Show(true);
	SetExitOnFrameDelete(false);
#else
	if (MolWinList.size()<=0){
		MolDisplayWin * temp = new MolDisplayWin(wxT("Untitled"));
		temp->Show();
		MolWinList.push_back(temp);
	}
	SetExitOnFrameDelete(true);
#endif
	
	if (splash) {
		wxSleep(1);
		delete splash;
	}

    return true;
}

int MpApp::OnRun() {
	if (gGoldenDumpMode) return gGoldenExitCode;
	if (gRenderImageMode) return gRenderExitCode;
	return wxApp::OnRun();
}

int MpApp::OnExit() {
	//If we are using the instance checker we must delete it here or we will leave a stale lock behind
	if (m_InstanceChecker) {
		delete m_InstanceChecker;
		m_InstanceChecker = NULL;
	}
	if (gPreferences) delete gPreferences;
	if (gPrefDefaults) delete gPrefDefaults;

    delete wxConfigBase::Set((wxConfigBase *) NULL);
    //delete config object if there is one created before  -Song Li
	
	//Free up the memory used by glf
	if (glf_initialized) {
		glfClose();
		glf_initialized = 0;
	}

    return 0;
}

void MpApp::createMainFrame(const wxString &filename) {
    MolDisplayWin *temp = NULL;

    if(filename.IsEmpty()) {
	    temp = new MolDisplayWin(wxT("Untitled"));
	    MolWinList.push_back(temp);
		temp->Show();
    } else {
		wxFileName fn(filename);
		temp = new MolDisplayWin(fn.GetFullName());
		MolWinList.push_back(temp);
		long r = temp->OpenFile(filename);
		if (r>0) temp->Show(true);
    }
#ifdef __WXMAC__
	menuHolder->Show(false);
#endif
}

void MpApp::ApplyPrefsToAll(WinPrefs * prefs) {
	std::list<MolDisplayWin *>::iterator win = MolWinList.begin();
	while (win != MolWinList.end()) {
		//MolDisplayWin * temp = (*win);
		(*win)->SetWindowPreferences(prefs);
		win++;
	}
}

void MpApp::AdjustAllMenus(void) {
	std::list<MolDisplayWin *>::iterator win = MolWinList.begin();
	while (win != MolWinList.end()) {
		(*win)->AdjustMenus();
		win++;
	}
}

void MpApp::CloseGlobalPrefs(void) {
	if (gPrefDlg) {
		gPrefDlg->Destroy();
		gPrefDlg = NULL;
	}
}

void MpApp::destroyMainFrame(MolDisplayWin *frame) {

	MolWinList.remove(frame);
#ifdef __WXMAC__
	// menuHolder doesn't exist in --golden-dump mode.
	if (MolWinList.size() <= 0 && menuHolder) {
		menuHolder->Show(true);
	}
#endif
}

void MpApp::menuFileQuit(wxCommandEvent &/*event*/) {
	//Need to loop over open files, prompting to save if needed
	//then exit
	std::list<MolDisplayWin *>::iterator win = MolWinList.begin();
	while (win != MolWinList.end()) {
			//Need to be careful since the close will remove the window from the list
			//so increment the iterator before closing.
		MolDisplayWin * temp = (*win);
		win++;
		if (!(temp->Close(false))) {
			// User aborted the close
			return;
		}
	}
		//Closeout all global scope windows here!
		//Global preferences window
	CloseGlobalPrefs();
		//Build tools pallette
	if (BuilderTool) BuilderTool->ClosePalette();
#ifdef __WXMAC__
	//Close the Mac menu bar holder and clear for exit.
	if (menuHolder)
		menuHolder->Close();
	SetExitOnFrameDelete(true);
#endif
}

void MpApp::menuHelpAbout(wxCommandEvent & WXUNUSED(event)) {
	//Display a simple modal about box
	AboutwxMacMolPlt * po = new AboutwxMacMolPlt(NULL);
	po->ShowModal();
    po->Destroy();
}

void MpApp::menuHelp(wxCommandEvent & WXUNUSED(event)) {
	//It seems possible to throw up a basic html viewer within the app, or just call out to the users
	//default browser.
	wxStandardPathsBase& gStdPaths = wxStandardPaths::Get();
	wxString pathname = gStdPaths.GetResourcesDir();
#ifdef __WXMAC__
	pathname.Remove(pathname.Length() - 34);
#endif
	pathname += wxT("/MacMolPlt_Manual.html");
	wxString url = wxT("file://") + pathname;
	wxLaunchDefaultBrowser(url, 0);
}
void MpApp::menuPreferences(wxCommandEvent & WXUNUSED(event)) {
	//Default application preferences
    if (gPrefDlg) { //need to bring it to the front...
        gPrefDlg->Raise();
    } else {
        gPrefDlg = new setPreference(NULL, true);
        gPrefDlg->Show();
    }
}
void MpApp::menuFileNew(wxCommandEvent &/*event*/) {
    createMainFrame();
}

void MpApp::menuFileOpen(wxCommandEvent &/*event*/) {
	//First need to use an open file dialog
	wxString filename = wxFileSelector(wxT("Choose a file to open"));
	//If the user chooses a file, create a window and have it process it.
	if (!filename.empty()) {
		createMainFrame(filename);
	}
}
#ifdef __WXMAC__
void MpApp::MacOpenFile(const wxString & filename) {
	// Cocoa may forward command-line paths as open-file events.
	if (gGoldenDumpMode || gRenderImageMode) return;

	if (filename.length() > 0) {
        createMainFrame(filename);
	}
}
#endif


BEGIN_EVENT_TABLE(MpApp, wxApp)
	EVT_MENU (wxID_NEW, MpApp::menuFileNew)
	EVT_MENU (wxID_OPEN, MpApp::menuFileOpen)
	EVT_MENU (wxID_EXIT, MpApp::menuFileQuit)
	EVT_MENU (wxID_PREFERENCES, MpApp::menuPreferences)
	EVT_MENU (wxID_ABOUT, MpApp::menuHelpAbout)
	EVT_MENU (wxID_HELP, MpApp::menuHelp)
END_EVENT_TABLE()

#ifdef __WXMAC__
macMenuWinPlaceholder::macMenuWinPlaceholder(const wxString &title,
                         const wxPoint  &position,
                         const wxSize   &size,
                         long            style,
                         const wxString &name)
            :wxFrame((wxWindow *)NULL, wxID_ANY, title,
                     position, size, style, name) {

    createMenuBar();
    SetMenuBar(menuBar);
}

macMenuWinPlaceholder::~macMenuWinPlaceholder() {
}

void macMenuWinPlaceholder::createMenuBar(void) {
    menuBar = new wxMenuBar;

    menuFile = new wxMenu;
    menuEdit = new wxMenu;
    menuHelp = new wxMenu;

    menuFile->Append(wxID_NEW, wxT("&New\tCtrl+N"));
    menuFile->Append(wxID_OPEN, wxT("&Open ...\tCtrl+O"));
    menuFile->AppendSeparator();
    menuFile->Append(wxID_EXIT, wxT("&Quit\tCtrl+Q"));
    
    menuEdit->Append(wxID_UNDO, wxT("&Undo\tCtrl+Z"));
    menuEdit->AppendSeparator();
    menuEdit->Append(wxID_CUT, wxT("Cu&t\tCtrl+X"));
    menuEdit->Append(wxID_COPY, wxT("&Copy\tCtrl+C"));
    menuEdit->Append(wxID_PASTE, wxT("&Paste\tCtrl+V"));
    menuEdit->Append(wxID_CLEAR, wxT("&Delete\tDel"));
    menuEdit->AppendSeparator();
    menuEdit->Append(wxID_SELECTALL, wxT("&Select all\tCtrl+A"));
    menuEdit->AppendSeparator();
    menuEdit->Append(wxID_PREFERENCES, wxT("Global Pr&eferences"));

    menuHelp->Append(wxID_ABOUT, wxT("&About ..."));

    menuBar->Append(menuFile, wxT("&File"));
    menuBar->Append(menuEdit, wxT("&Edit"));
    menuBar->Append(menuHelp, wxT("&Help"));
}
#endif

// Tell wxWidgets to start the program:
#ifdef __WXMSW__
IMPLEMENT_APP(MpApp)
#else
int main(int argc, char **argv) {

	//For OS X and Linux the application can be started up in either regular GUI mode or in a
	//command line mode (with very limited functionality). The choice depends on any command
	//line arguments. If no arguments or file names (only) are given then choose the GUI mode
	//which will open the specified files for display or an empty window. If there are any flags
	//(-h/--help, -v/--version or -b/--batch) choose the headless mode. In both cases the command
	//line arguments are parsed in the Init callback for the the wx App.
#ifdef __WXMAC__
	//It appears that older MacOS X versions are tacking on a -psn_0_#### (process serial number) when
	//launched from the finder. This screws up the following logic so need to catch and fix.
	if (argc > 1) {
		if (!strncmp("-psn",argv[1], 4)) argc = 1;
	}
#endif
	
	if (argc == 4 && !strcmp(argv[1], "--golden-dump")) {
		gGoldenDumpMode = true;
		gGoldenInput = wxString::FromUTF8(argv[2]);
		gGoldenOutput = wxString::FromUTF8(argv[3]);
#ifdef __WXMAC__
		MacIgnoreSavedWindowState();
#endif
		argc = 1;
		new MpApp;
		return wxEntry(argc, argv);
	}
	if ((argc == 5 || argc == 6) && !strcmp(argv[1], "--render-image")) {
		gRenderImageMode = true;
		gRenderInput = wxString::FromUTF8(argv[2]);
		gRenderStyle = wxString::FromUTF8(argv[3]);
		gRenderOutput = wxString::FromUTF8(argv[4]);
		if (argc == 6) {
			const wxString size = wxString::FromUTF8(argv[5]);
			wxString width, height;
			gRenderWidth = 0;
			gRenderHeight = 0;
			if (size.Find('x') > 0) {
				width = size.BeforeFirst('x');
				height = size.AfterFirst('x');
					long parsedWidth = 0;
					long parsedHeight = 0;
					if (width.ToLong(&parsedWidth) && height.ToLong(&parsedHeight)) {
						gRenderWidth = (int) parsedWidth;
						gRenderHeight = (int) parsedHeight;
					}
			}
			if (gRenderWidth < 1 || gRenderHeight < 1) {
				fprintf(stderr, "render-image: invalid size '%s' (use WIDTHxHEIGHT)\n",
						(const char *) size.mb_str(wxConvUTF8));
				return 1;
			}
		}
#ifdef __WXMAC__
		MacIgnoreSavedWindowState();
#endif
		argc = 1;
		new MpApp;
		return wxEntry(argc, argv);
	}

	// --pick-compare <input> <style> [WIDTHxHEIGHT [STEP [MAX_DISAGREEMENTS]]]
	if (argc >= 4 && argc <= 7 && !strcmp(argv[1], "--pick-compare")) {
		gPickCompareMode = true;
		gRenderImageMode = true;
		gPickInput = wxString::FromUTF8(argv[2]);
		gPickStyle = wxString::FromUTF8(argv[3]);
		long width = 0, height = 0, step = 0;
		if (argc >= 5) {
			const wxString size = wxString::FromUTF8(argv[4]);
			if (!size.BeforeFirst('x').ToLong(&width) || !size.AfterFirst('x').ToLong(&height) ||
				width < 1 || height < 1) {
				fprintf(stderr, "pick-compare: invalid size '%s' (use WIDTHxHEIGHT)\n", argv[4]);
				return 1;
			}
			gPickWidth = (int) width;
			gPickHeight = (int) height;
		}
		if (argc >= 6) {
			if (!wxString::FromUTF8(argv[5]).ToLong(&step) || step < 1) {
				fprintf(stderr, "pick-compare: invalid step '%s'\n", argv[5]);
				return 1;
			}
			gPickStep = (int) step;
		}
		if (argc == 7 && !wxString::FromUTF8(argv[6]).ToLong(&gPickMaxDisagreements)) {
			fprintf(stderr, "pick-compare: invalid maximum '%s'\n", argv[6]);
			return 1;
		}
#ifdef __WXMAC__
		MacIgnoreSavedWindowState();
#endif
		argc = 1;
		new MpApp;
		return wxEntry(argc, argv);
	}

	//Since flags should come first just test the first character of the first argument
	if (argc >= 2 && (argv[1][0] == '-')) {
		/*MpAppNoGUI *guiless_app = */ new MpAppNoGUI;
	} else {
		/*MpApp *gui_app = */ new MpApp;
	}

	return wxEntry(argc, argv);

}

bool MpAppNoGUI::OnInit() {
	bool returnval=false;

    // Parse command line 
	wxString cmdFilename; 
	wxCmdLineParser cmdParser(g_cmdLineDesc, argc, argv);
	cmdParser.SetLogo(wxT("MacMolPlt usage includes opening one or more files for display or specifying\n")
					  wxT("a single file for batch conversion to a POV file. The remaining options are\n")
					  wxT("given by themselves."));
	int res;

	wxLogNull log; 
	// Pass false to suppress auto Usage() message 
	res = cmdParser.Parse(false); 

	// Check if the user asked for command-line help 
	if (res == -1 || res > 0 || cmdParser.Found(wxT("h"))) 
	{ 
		cmdParser.Usage(); 
		return !(res>0);
	} 

	// Check if the user asked for the version 
	if (cmdParser.Found(wxT("v"))) { 
		wxString msg;
		wxString date(wxString::FromAscii(__DATE__)); 
		msg.Printf(wxT("wxMacMolPlt, (c) Iowa State University, 2008-2012,\n")
					   wxT("Version %s, "), wxT(wxMacMolPlt_VERSION));
		msg += wxT("Built on ");
		msg += date;
		msg += wxT("\n");
		// This appears to be the best way to get the output to the console so it isn't lost when we exit.
		wxMessageOutput* msgOut = wxMessageOutput::Get();
		if ( msgOut )
		{
			msgOut->Printf( wxT("%s"), msg.c_str() );
		}
		return true;
	}
	
	wxString pov_file;
	if (cmdParser.Found(_T("b"), &pov_file)) {
	//	std::cout << "pov_file.ToAscii(): " << pov_file.ToAscii() << std::endl;

#ifdef __LINUX__
		wxStandardPathsBase& gStdPaths = wxStandardPaths::Get();

		//It has become apparent that wx is not determining the install prefix
		//correctly on linux. So set it here as a workaround
		// Ok I don't know how else to get the wxStandardPaths class?
		wxStandardPaths * paths = (wxStandardPaths * ) &gStdPaths;
		if (strcmp(INSTALL_PREFIX, "NONE"))
			paths->SetInstallPrefix(wxString(INSTALL_PREFIX, wxConvUTF8));
		else
			paths->SetInstallPrefix(wxString("/usr/local", wxConvUTF8));
#endif

		gPreferences = new WinPrefs;
		gPrefDefaults = new WinPrefs;

		gPrefDefaults->ReadDefaultPrefs(DefaultPrefsPath());
		*gPreferences = *gPrefDefaults;
		gPreferences->ReadUserPrefs(UserPrefsPath());

		// std::cout << "(int) rc: " << (int) rc << std::endl; 
		// std::cout << "pov_file: " << pov_file << std::endl; 

		MoleculeData *moldata = new MoleculeData(NULL);
		FILE *f = fopen(cmdParser.GetParam(0).ToAscii(), "rb");
		BufferFile *bfile = new BufferFile(f, false);
		moldata->OpenCMLFile(bfile, gPreferences, NULL, NULL, true);
		delete bfile;
		fclose(f);

		f = fopen(pov_file.ToAscii(), "wb");
		bfile = new BufferFile(f, true);
		moldata->ExportPOV(bfile, gPreferences);
		delete bfile;
		fclose(f);

		delete gPreferences;
		delete gPrefDefaults;
		delete moldata;
		returnval = true;
	}
	return returnval;

}

int MpAppNoGUI::OnRun() {
	return 0;
}
#endif
