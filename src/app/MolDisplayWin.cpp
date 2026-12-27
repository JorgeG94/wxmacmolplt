/*
 * (c) 2005-2006 Iowa State University
 *     see the LICENSE file in the top level directory
 */

/***************************************
 * MolDisplayWin.cpp
 ***************************************/

#include "Globals.h"
#include "mmp_gl.h"
#include "WxCoreConvert.h"
#include "CoreError.h"
#include "GeometryCleanup.h"
#include "GlobalExceptions.h"
#include "Log.h"
#include "ExportWriters.h"
#include "MolDisplayWin.h"
#include "FileReader.h"
#include "RenderBackend.h"
#include "Prefs.h"
#include "main.h"
#include "Frame.h"
#include "BasisSet.h"
#include "InputData.h"
#include "Math3D.h"
#include "myFiles.h"
#include "setscreenplane.h"
#include "bondsdlg.h"
#include "coordinateswindow.h"
#include "energyplotdialog.h"
#include "VirtualSphere.h"
#include "Internals.h"
#include "llmdialog.h"
#include "setbondlength.h"
#include "appendframesoptions.h"
#include "PublicationImageDialog.h"
#include "exportoptionsdialog.h"
#include "frequenciesdialog.h"
#include "spectradialog.h"
#include "fragmentsdialog.h"
#include "orbitalsdialog.h"
#include "FrameFragmenter.h"
#include "inputbuilderframe.h"
#include "surfaceswindow.h"
#include "choosevecgroup.h"
#include "coordinateoffset.h"
#include "frameenergy.h"
#include "build_palette.h"
#include "printoptions.h"
#include "windowparameters.h"
#include "zmatrixcalculator.h"
#include "confirmtransitiondialog.h"
#include "transitionstatedialog.h"
#include "zmatrixdialog.h"
#include "symmetrypointgroupdlg.h"
#include "setPreference.h"
#include "selectfiletype.h"
#include "MyTypes.h"
#include <wx/clipbrd.h>
#include <wx/dataobj.h>
#include <wx/filename.h>
#include <wx/image.h>
#include <wx/printdlg.h>
#include <wx/mstream.h>
#include <wx/display.h>
#include <wx/stdpaths.h>
#include <wx/toolbar.h>
#include <wx/quantize.h>

#ifdef __WXMSW__
#include <stdio.h>
#endif
#include <chrono>
#include "Log.h"
#include <algorithm>
#include <cstring>
#include <memory>
#include <optional>
#include <string>
#include <utility>

extern WinPrefs * gPreferences;
extern BuilderInterface * BuilderTool;
extern WindowData	gWindowDefault;

using namespace std;

//Local use class to hold data during the animation of normal modes
class ModeAnimation {
public:
	std::vector<CPoint3D>   SavedCoordinates;
	std::vector<CPoint3D>   ModeOffset;
	float                   offsetFactor;
	int                     iPoint;
	int                     inc;
	int                     NumPoints;
	wxTimer                 m_timer;
	bool                    SavedDrawMode;
};

//derive a status bar class so we can add the scrollbar
class MolStatusBar : public wxStatusBar {
public:
	MolStatusBar(MolDisplayWin * parent);
	
	void OnScrollBarChange(wxScrollEvent & event);
	void SetScrollBar(int pos, int range);
	void SetScrollBarValue(int pos);
	void OnSize(wxSizeEvent & event);

private:
	MolDisplayWin *	myParent;
	wxScrollBar *	myScroll;
		
	DECLARE_EVENT_TABLE()
};

BEGIN_EVENT_TABLE(MolStatusBar, wxStatusBar)
	EVT_SIZE(MolStatusBar::OnSize)
	EVT_COMMAND_SCROLL(MMP_FRAMESCROLLBAR, MolStatusBar::OnScrollBarChange )
END_EVENT_TABLE()

//Class to hold CML data on the clipboard
//This is really intended for internal use for copying data from one file to another.
class wxCMLDataObject : public wxDataObjectSimple {
public:
	explicit wxCMLDataObject(std::string cmlText = std::string())
		: wxDataObjectSimple(_("CML")), CML(std::move(cmlText)) {}
	//The text, for a BufferFile to read from. It belongs to this object.
	std::string & GetCML(void) { return CML; }
	virtual size_t GetDataSize(void) const { return CML.size(); }
	//buf holds GetDataSize() bytes: there is no room for a terminating null
	virtual bool GetDataHere(void * buf) const {
		if (CML.empty()) return false;
		std::memcpy(buf, CML.data(), CML.size());
		return true;
	}
	virtual bool SetData(size_t len, const void * buf) {
		CML.clear();
		if (len == 0 || !buf) return false;
		CML.assign(static_cast<const char *>(buf), len);
		//some platforms pad the data with nulls
		CML.resize(std::strlen(CML.c_str()));
		return !CML.empty();
	}

private:
	std::string CML;
	DECLARE_NO_COPY_CLASS(wxCMLDataObject)
};

#include <iostream>
MolDisplayWin::MolDisplayWin(const wxString &title,
						 const wxPoint  &position,
						 const wxSize   &size,
						 long            style,
						 const wxString &name)
	: wxFrame(NULL, wxID_ANY, title, position, size, style, name) {

	MainData = new MoleculeData(this);
	Prefs = new WinPrefs;
	*Prefs = *gPreferences;
	Dirty = false;
	OperationInProgress = false;
	ModeAnimationData = NULL;
	bondsWindow = NULL;
	coordsWindow = NULL;
	energyPlotWindow = NULL;
	frequenciesWindow = NULL;
	spectraWindow = NULL;
	surfacesWindow = NULL;
	inputBuilderWindow = NULL;
	prefsDlg = NULL;
	zMatCalcDlg = NULL;
	
	winData = gWindowDefault;
		
	pageSetupData = NULL;
	printData = NULL;
	myStatus = NULL;

	show_fullscreen = false;
	mHighliteState = false;
	window_just_focused = false;
	mAltModifyingToolBar = false;
	edit_symmetrically = false;
	do_rotate_annotation = false;
	glCanvas = NULL;	// ReleaseLists may run before the canvas exists
	sceneValid_ = false;
	sceneGeneration_ = 0;

	toolbar = NULL;
	lasso_has_area = false;
	show_bond_sites = true;

	status_timer.SetOwner(this, MMP_STATUS_TIMER);
	rotate_timer.SetOwner(this, MMP_ROTATE_TIMER);

#ifdef _MSC_VER
	//Visual studio is a total pile.
	//The %n format specifier is disabled by default and
	//putting this in the app init function didn't work.
	_set_printf_count_output(1);
#endif

	myStatus = new MolStatusBar(this);
	SetStatusBar(myStatus);
	
	int attribs[] = {WX_GL_RGBA, WX_GL_DOUBLEBUFFER, WX_GL_DEPTH_SIZE, 16,
	                 0, 0};
	bool do_stereo = false;
	if (Prefs->UseStereo()) {
		attribs[4] = WX_GL_STEREO;
		if (wxGLCanvas::IsDisplaySupported(attribs)) {
			do_stereo = true;
		} else {
			attribs[4] = 0;
		}
	}
	glCanvas = new MpGLCanvas(this, wxID_ANY, wxPoint(0,0), wxDefaultSize,
	                          attribs, do_stereo);
	glCanvas->SetPrefs(Prefs);
	
	createMenuBar();
	SetMenuBar(menuBar);
	/* SizeChanged(); */
	glCanvas->SetFocus();
		
		//init the inertia for the autorotation to something reasonable
	inertia.x = 1;
	inertia.y = 1;
	
	/* Show(true); */
	AdjustMenus();

	// If this is a new/empty window default to edit mode (title should be
	// "Untitled")
	if (!title.Cmp(wxT("Untitled"))) {
		Prefs->SetToolbarShown(true);
		ShowToolbar();
		menuBuild->Check(MMP_SHOW_TOOLBAR, Prefs->ToolbarShown());

		wxCommandEvent foo;
		foo.SetId(MMP_TOOL_HAND);
		OnToggleTool(foo);
	}

//	SetClientSize(wxSize(400, 400));
	SetSize(ToWx(winData.GetMolWinRect()));

	if (!gGoldenDumpMode && !gRenderImageMode) Show();
}

MolDisplayWin::~MolDisplayWin() {
	//As long as all related windows indicate this window as their
	//parent when they are created, they will be automatically destroyed
	//when this window is destroyed.
	if (printData) delete printData;
	if (pageSetupData) delete pageSetupData;
	glCanvas->SetPrefs(NULL);
	if (ModeAnimationData) {
		delete ModeAnimationData;
		ModeAnimationData = NULL;
	}

	ProgressInd.reset(); //before the data it may be reporting on

	if (MainData != NULL) {
		delete MainData;
		MainData = NULL;
	}

	if (Prefs != NULL) {
		delete Prefs;
		Prefs = NULL;
	}

	// Since the periodic table dialog no longer has a parent, the application
	// will stay open if the dialog is open but no MolDisplayWins are.  So,
	// if this is the last MolDisplayWin that's open, we close the periodic
	// dialog in order for the whole application to close.
#ifndef __WXMAC__
	MpApp *app = (MpApp *) wxTheApp;
	if (app->WindowCount() == 0) {
		BuilderTool->ClosePalette();
	}
#endif
}

void MolDisplayWin::getCanvasSize(int *width, int *height) {
	int w, h;
	glCanvas->GetClientSize(&w, &h);
	*width = w;
	*height = h;
}

void MolDisplayWin::eventSize(wxSizeEvent &event) {
	event.Skip();
}

void MolDisplayWin::OnMenuOpen(wxMenuEvent & event) {
//	StopAnimations();
	event.Skip();
}

void MolDisplayWin::OnKillFocus(wxFocusEvent & event) {
	StopAnimations();
	event.Skip();
}

void MolDisplayWin::OnActivate(wxActivateEvent & event) {
	if (event.GetActive()) {
		window_just_focused = true;
		glCanvas->eventWindowActivated(event);
	} else {
//		StopAnimations();
	}
	event.Skip();
}

bool MolDisplayWin::JustFocused(void) {
	return window_just_focused;
}

void MolDisplayWin::StopAnimations(void) {
	bool resetNeeded = false;

	if (m_timer.IsRunning()) {
		m_timer.Stop();
		timerRunning = false;
		resetNeeded = true;
	}
	if (ModeAnimationData) { //if data already exists toggle off the animation
		ModeAnimationData->m_timer.Stop();
		MainData->SetDrawMode(ModeAnimationData->SavedDrawMode);
		for (int iatm=0; iatm<(MainData->GetCurrentFramePtr()->GetNumAtoms()); iatm++) {
			MainData->GetCurrentFramePtr()->GetAtom(iatm).Position = ModeAnimationData->SavedCoordinates[iatm];
		}
		delete ModeAnimationData;
		ModeAnimationData = NULL;
		resetNeeded = true;
	}
	if (resetNeeded) ResetModel(false);

	// It's kind of nice to leave the auto-rotation running.  Otherwise, if we
	// leave the window, we've got to start it going again.  If you don't like
	// this, uncomment the next lines.
	// if (rotate_timer.IsRunning()) { 
		// rotate_timer.Stop(); 
	// } 
}

void MolDisplayWin::OnFrameAnimationTimer(wxTimerEvent & /*event*/) {
	if (MainData->GetCurrentFrame()>=MainData->GetNumFrames())
		ChangeFrames(1);
	else
		ChangeFrames(MainData->GetCurrentFrame()+1);
}

void MolDisplayWin::createMenuBar(void) {
	menuBar = new wxMenuBar;

	menuFile = new wxMenu;
	menuEdit = new wxMenu;
	menuView = new wxMenu;
	menuBuild = new wxMenu;
	menuMolecule = new wxMenu;
	menuWindow = new wxMenu;
	menuWorkflows = new wxMenu;
	menuHelp = new wxMenu;

	menuFile->Append(wxID_NEW, wxT("&New\tCtrl+N"), _("Open a new empty window"));
	menuFile->Append(MMP_NEWFRAME, wxT("Append New Frame"), wxT("Add a new, empty frame"));
	menuFile->Append(wxID_OPEN, wxT("&Open ...\tCtrl+O"), wxT("Open a file into a new window"));
	menuFile->Append(MMP_ADDFRAMES, wxT("Add Frames from File..."), wxT("Add additional geometries to this window from a file"));
	menuFile->Append(wxID_SAVE, wxT("&Save\tCtrl+S"));
	menuFile->Append(wxID_SAVEAS, wxT("Save &as ...\tCtrl+Shift+S"));
	menuFile->Append(wxID_CLOSE, wxT("&Close\tCtrl+W"));
	menuFile->AppendSeparator();
	menuFile->Append(MMP_DELETEFRAME, wxT("Delete Frame"), wxT("Delete the visible geometry point"));
	menuFile->AppendSeparator();
	menuFile->Append(MMP_IMPORTMENU, wxT("Import..."), wxT("Import a $VEC group from a GAMESS dat file"));
	menuFile->Append(MMP_EXPORT, wxT("Export..."), wxT("Export this window to one of a variety of formats"));
	menuFile->Append(MMP_EXPORT_PUBLICATION, wxT("Export Publication Image..."),
					 wxT("Save a ray traced picture of the atoms and bonds"));
	menuFile->AppendSeparator();
	menuFile->Append(wxID_PRINT_SETUP, wxT("Page Set&up ..."));
	menuFile->Append(MMP_PRINTOPTIONS, wxT("Print Options ..."));
	menuFile->Append(wxID_PREVIEW, wxT("Print Pre&view\tCtrl+Shift+P"));
	menuFile->Append(wxID_PRINT, wxT("&Print ...\tCtrl+P"));
	menuFile->AppendSeparator();
	menuFile->Append(wxID_EXIT, wxT("&Quit\tCtrl+Q"));
	
	menuEdit->Append(wxID_UNDO, wxT("&Undo\tCtrl+Z"));
	menuEdit->Append(wxID_REDO, wxT("&Redo\tCtrl+Shift+Z"));
	menuEdit->AppendSeparator();
	menuEdit->Append(wxID_CUT, wxT("Cu&t\tCtrl+X"));
	menuEdit->Append(wxID_COPY, wxT("&Copy\tCtrl+C"), wxT("Copy the coordinates in XYZ format"));
	menuEdit->Append(MMP_COPYCOORDS, wxT("Copy GAMESS Coordinates"),
					 wxT("Copy the current set of coordinates as plain text in GAMESS style"));
	menuEdit->Append(MMP_COPYIMAGE, wxT("Copy &Image\tShift+Ctrl+C"),
					 wxT("Copy the display as an image"));
	menuEdit->Append(wxID_PASTE, wxT("&Paste\tCtrl+V"));
	menuEdit->Append(wxID_CLEAR, wxT("&Delete\tDel"));
	menuEdit->AppendSeparator();
	menuEdit->Append(MMP_SELECT_ALL, wxT("&Select All\tCtrl+A"));
	menuEdit->Append(MMP_SELECT_NONE, wxT("Select &None\tShift+Ctrl+A"));
	menuEdit->AppendSeparator();
	menuEdit->Append(wxID_PREFERENCES, wxT("Global Pr&eferences"), wxT("Edit the default preferences for new windows"));

	menuView->AppendCheckItem(MMP_SHOWMODE, wxT("Show &Normal Mode\tCtrl+D"), wxT("Display the vibrational motion as mass-weighted vectors"));
	menuView->Append(MMP_ANIMATEMODE, wxT("&Animate Mode\tShift+Ctrl+M"), wxT("Animate the vibration, click outside the window to stop"));
	menuView->Append(MMP_OFFSETMODE, wxT("&Offset along mode..."), wxT("Generate a new set of coordinates by moving along the current mode"));
	menuView->Append(MMP_PREVMODE, wxT("&Previous Normal Mode\tCtrl+["));
	menuView->Append(MMP_NEXTMODE, wxT("Ne&xt Normal &Mode\tCtrl+]"));
	menuView->AppendCheckItem(MMP_SHOWGRADIENT, wxT("Show Energy Gradient\tCtrl+G"));
	menuView->AppendSeparator();
	menuView->AppendCheckItem(MMP_SHOWAXIS, wxT("Show Ax&is"), wxT("Display the cartesian axis"));
	menuView->AppendCheckItem(MMP_COLORFRAGMENTS, _("Color by Fra&gment"),
							  _("Color each fragment and mark the bonds the fragmentation cuts"));
	menuView->AppendCheckItem(MMP_SHOWSYMMETRYOPERATOR, _("Show S&ymmetry Operators"), _("Overlays the symmetry operators for the current point group. Not all point groups are supported."));
	
	menuViewLabels = new wxMenu;
	menuView->Append(MMP_ATOMLABELSSUBMENU, wxT("Atom &Labels"), menuViewLabels);
	menuViewLabels->AppendRadioItem(MMP_NO_ATOMLABEL, wxT("&None"));
	menuViewLabels->AppendRadioItem(MMP_SHOWATOMLABELS, wxT("Atomic &Symbol"));
	menuViewLabels->AppendRadioItem(MMP_SHOWATOMNUMBER, wxT("Atom &Number"));
	menuViewLabels->AppendRadioItem(MMP_BOTHATOMLABELS, wxT("S&ymbols and Numbers"));
	
	menuViewStyle = new wxMenu;
	menuView->Append(MMP_DISPLAYMODESUBMENU, _("&Display Style"), menuViewStyle);
	menuViewStyle->AppendRadioItem(MMP_WIREFRAMEMODE, _("Wire Frame"), _("Display as bonds only"));
	menuViewStyle->AppendRadioItem(MMP_BALLANDSTICKMODE, _("Ball and Stick"), _("Tradiational display mode, sphere size can be adjusted in the preferences"));
	menuViewStyle->AppendSeparator();
	menuViewStyle->AppendCheckItem(MMP_EFP_WIREFRAME, _("Show Effective Fragments as Wire Frame"), _("Overide the display mode for EFP solvent molecules"));
	menuViewStyle->AppendSeparator();
	menuViewStyle->AppendCheckItem(MMP_SHOWPATTERN, _("Show Atom Patterns"), _("Overlay a 2D pattern on the atom spheres (Ball and Stick mode only)"));

	wxMenu * menuViewToggleVis = new wxMenu;
	menuView->Append(MMP_DISPLAYMODESUBMENU, _("&Toggle visibility of"), menuViewToggleVis);
	menuViewToggleVis->Append(MMP_TOGGLEABINITIO, _("&ab initio atoms\tAlt-a"), _("Show/Hide ab initio atoms"));
	menuViewToggleVis->Append(MMP_TOGGLEMMATOMS, _("&MM atoms\tAlt-s"), _("Show/Hide Molecular Mechanics atoms"));
	menuViewToggleVis->Append(MMP_TOGGLEEFPATOMS, _("&Effective Fragment atoms\tAlt-e"), _("Show/Hide EFP atoms"));
	
	menuViewAnnotations = new wxMenu;
	menuViewAnnotations->Append(MMP_ADDMARKANNOTATION, _("&Mark Selected"), _("Mark the selected atom(s), right-click to remove"));
	menuViewAnnotations->Append(MMP_ADDLENGTHANNOTATION, _("Display &Length"), _("Select 2 atoms then right-click on one of them"));
	menuViewAnnotations->Append(MMP_ADDANGLEANNOTATION, _("Display &Angle"), _("Select 3 atoms then right-click on one of them"));
	menuViewAnnotations->Append(MMP_ADDDIHEDRALANNOTATION, _("Display Di&hedral"), _("Select 4 atoms then right-click on one of them"));
	menuViewAnnotations->Append(MMP_DELETEALLANNOTATIONS, _("&Delete all annotations"), _("Remove all annotations or right-click on the annotation"));
	menuView->Append(MMP_ANNOTATIONSSUBMENU, _("&Annotations"), menuViewAnnotations, _("Annotate the molecule display"));
	
	menuView->Append(MMP_ANIMATEFRAMES, wxT("Animate &Frames\tCtrl+F"), wxT("Run through the geometries producing an animation"));
	menuView->Append(MMP_SHRINK10, wxT("&Shrink 10%\tCtrl-down"), _T("Reduce size by 10%"));
	menuView->Append(MMP_ENLARGE10, wxT("&Enlarge 10%\tCtrl-up"), _T("Enlarge size by 10%"));
	menuView->Append(MMP_CENTER, wxT("&Center View"), _T("Center the molecule in the window"));
	menuView->Append(MMP_AUTOROTATE, wxT("Start AutoRotation"), _T("Start/Stop the molecule autorotation"));
	
	menuViewRotate = new wxMenu;
	menuView->Append(MMP_ROTATESUBMENU, wxT("&Rotate ..."), menuViewRotate);
	menuView->Append(MMP_WINDOWPARAMETERS, wxT("Set &Window Parameters..."));

	menuView->AppendSeparator();
	menuView->AppendCheckItem(MMP_SHOW_FULLSCREEN, _("Show Fullscreen"), _("Display in full screen mode"));

	menuViewRotate->Append(MMP_ROTATETOXAXIS, wxT("to &X-axis"));
	menuViewRotate->Append(MMP_ROTATETOYAXIS, wxT("to &Y-axis"));
	menuViewRotate->Append(MMP_ROTATETOZAXIS, wxT("to &Z-axis"));
	menuViewRotate->Append(MMP_ROTATE180HOR, wxT("180 degrees &Horizontal"));
	menuViewRotate->Append(MMP_ROTATE180VER, wxT("180 degrees &Vertical"));
	menuViewRotate->Append(MMP_ROTATEPRINC, wxT("to &Principal Orientation"));
	menuViewRotate->Append(MMP_ROTATEOTHER, wxT("&Other..."));

#ifdef ENABLE_INTERACTIVE_MODE
	menuBuild->AppendCheckItem(MMP_SHOW_TOOLBAR, _("Show Toolbar\tCtrl+I"), _("Show tools for viewing and editing atoms"));
#endif
	menuBuild->AppendCheckItem(MMP_SHOWBUILDTOOLS, _("Show Build &Tools\tCtrl+T"), _("Display build tools palette"));
#ifdef ENABLE_INTERACTIVE_MODE
	menuBuild->AppendSeparator();
	menuBuild->Append(MMP_ADDHYDROGENS, wxT("Add &Hydrogens"), _T("Complete moleclues by adding hydrogens to incomplete bonds"));
	menuBuild->Append(MMP_DELETEHYDROGENS, wxT("&Delete Hydrogens"), _T("Remove terminal hydrogens (Does not apply to effective fragments or SIMOMM atoms)"));
	menuBuild->Append(
		MMP_CLEANUPGEOMETRY, _("&Clean Up Geometry"),
		_("Relax the structure with a quick force field (needs the edit tool, and a frame without "
		  "computed results, effective fragments or SIMOMM atoms)"));
	menuBuild->AppendCheckItem(MMP_SHOWBONDSITES, wxT("&Show Bonding Sites"), _T("Click on a site to add an atom"));
	menuBuild->AppendCheckItem(MMP_SYMMETRY_EDIT, wxT("Edit with Symmetry"), _T(""));
	/* menuBuild->Append(MMP_SYMMETRY_REGEN, wxT("Regenerate Symmetry"), _T("")); */
	menuBuild->AppendSeparator();
	menuBuild->Append(MMP_SAVESTRUCTURE, wxT("Prototype Selection"), _T("Save structure as a prototype in builder"));
#endif
	
	menuMolecule->Append(MMP_SETBONDLENGTH, wxT("Set Bonds..."), _("Apply the automated bond determination with several options"));
	menuMolecule->Append(MMP_ENERGYEDIT, wxT("Set &Frame Energy..."));
	menuMolecule->Append(MMP_CREATELLMPATH, wxT("Create &LLM Path..."), _("Create a Linear Least Motion path between this geometry and the next one"));
	menuMolecule->Append(MMP_MINFRAMEMOVEMENTS, wxT("&Minimize Frame Movements"), _("Reorient each frame so as to minimize the movement of each atom"));
	menuMolecule->AppendSeparator();
	menuSetPG = new wxMenu;
	menuSetPG->Append(MMP_CURPOINTGROUP, _("cur pg"), _("Currently selected point group"));
	menuPointGroup = new wxMenu;
	menuPointGroup->AppendRadioItem(MMP_PGC1, _("C1"));
	menuPointGroup->AppendRadioItem(MMP_PGCS, _("Cs"));
	menuPointGroup->AppendRadioItem(MMP_PGCI, _("Ci"));
	menuPointGroup->AppendRadioItem(MMP_PGCNH, _("Cnh"));
	menuPointGroup->AppendRadioItem(MMP_PGCNV, _("Cnv"));
	menuPointGroup->AppendRadioItem(MMP_PGCN, _("Cn"));
	menuPointGroup->AppendRadioItem(MMP_PGS2N, _("S2n"));
	menuPointGroup->AppendRadioItem(MMP_PGDND, _("Dnd"));
	menuPointGroup->AppendRadioItem(MMP_PGDNH, _("Dnh"));
	menuPointGroup->AppendRadioItem(MMP_PGDN, _("Dn"));
	menuPointGroup->AppendRadioItem(MMP_PGTD, _("Td"));
	menuPointGroup->AppendRadioItem(MMP_PGTH, _("Th"));
	menuPointGroup->AppendRadioItem(MMP_PGT, _("T"));
	menuPointGroup->AppendRadioItem(MMP_PGOH, _("Oh"));
	menuPointGroup->AppendRadioItem(MMP_PGO, _("O"));
	menuPGOrder = new wxMenu;
	menuPGOrder->AppendRadioItem(MMP_PGORDER2, _("2"));
	menuPGOrder->AppendRadioItem(MMP_PGORDER3, _("3"));
	menuPGOrder->AppendRadioItem(MMP_PGORDER4, _("4"));
	menuPGOrder->AppendRadioItem(MMP_PGORDER5, _("5"));
	menuPGOrder->AppendRadioItem(MMP_PGORDER6, _("6"));
	menuPGOrder->AppendRadioItem(MMP_PGORDER7, _("7"));
	menuPGOrder->AppendRadioItem(MMP_PGORDER8, _("8"));
	
	menuSetPG->Append(wxID_ANY, _("&Point Group"), menuPointGroup, _("Select the Point Group"));
	menuSetPG->Append(MMP_POINTGROUPORDER, _("&Order of Principal Axis"), menuPGOrder, _("Set the order of the principle rotation axis, if any"));
	menuMolecule->Append(wxID_ANY, _("Set &Point Group"), menuSetPG, _("Manually set the point group"));
	menuMolecule->Append(MMP_DETERMINEPG, _("Determine Point Group"), _("Compute the point group for the current coordinates"));
	menuMolecule->Append(MMP_SYMADAPTCOORDS, _("Set &Coordinates to Principal Orientation"), _("Transform coordinates to the symmetry adapted principle orientation"));
	menuMolecule->AppendSeparator();
	menuMolecule->Append(MMP_CONVERTTOBOHR, wxT("Convert to &Bohr"));
	menuMolecule->Append(MMP_CONVERTTOANGSTROMS, wxT("Convert to &Angstroms"));
	menuMolecule->Append(MMP_INVERTNORMALMODE, wxT("&Invert Normal Mode"), _T("Multiply the normal mode by -1 to invert the direction of the vectors"));
// TODO:  Create menu items for remaining menus

	menuWindow->Append(MMP_BONDSWINDOW, wxT("&Bonds"), _("View/edit the bonding within the molecule"));
	menuWindow->Append(MMP_COORDSWINDOW, wxT("&Coordinates"), _("View/edit cartesian or internal coordinates"));
	menuWindow->Append(MMP_ENERGYPLOTWINDOW, wxT("&Energy Plot"), _("A plot of the energy for each geometry"));
	menuWindow->Append(MMP_FREQUENCIESWINDOW, wxT("&Frequencies"), _("Plot the vibrational frequencies"));
	menuWindow->Append(MMP_SPECTRAWINDOW, wxT("S&pectra"), _("Plot the UV-vis and NMR spectra"));
	menuWindow->Append(MMP_INPUTBUILDERWINDOW, wxT("&Input Builder"),
					   _("Generate a GAMESS, metalquicha or terco input file"));
	menuWindow->Append(MMP_ORBITALSWINDOW, _("&Orbitals"),
					   _("List the molecular orbitals and draw the one selected"));
	/* menuWindow->Append(MMP_INPUT_WIZARD, wxT("&Input Builder Wizard"), _T("Easily generate a GAMESS input file")); */
	menuWindow->Append(MMP_SURFACESWINDOW, wxT("&Surfaces"),
					   _T("Add/Edit/Remove various surface types"));
	menuWindow->Append(MMP_ZMATRIXCALC, wxT("&Z-Matrix Calculator"), _("Compute bond lengths/angles or dihedrals between any set of atoms"));
	menuWindow->Append(MMP_LOCAL_PREFERENCES, wxT("Pr&eferences"), _T("Edit the preferences for this window"));

	menuWorkflows->Append(
		MMP_TRANSITIONSTATEWINDOW, _("&Transition State Setup"),
		_("Go from a reactant and a product to a guess at the transition state between them"));
	menuWorkflows->Append(MMP_CONFIRMTRANSITIONWINDOW, _("&Confirm Transition State"),
						  _("Compute the frequencies of a transition state and see whether its "
							"imaginary mode connects the reactant and the product"));
	menuWorkflows->Append(
		MMP_FRAGMENTSWINDOW, _("&Fragments"),
		_("Divide the molecule into fragments, list them and look at some alone"));
	menuWorkflows->Append(MMP_ZMATRIXWINDOW, _("&Z-Matrix"),
						  _("Build and edit the molecule by bond lengths, angles and dihedrals"));

	menuBar->Append(menuFile, wxT("&File"));
	menuBar->Append(menuEdit, wxT("&Edit"));
	menuBar->Append(menuView, wxT("&View"));
	menuBar->Append(menuBuild, wxT("&Builder"));
	menuBar->Append(menuMolecule, wxT("&Molecule"));
	menuBar->Append(menuWorkflows, _("Wor&kflows"));
	menuBar->Append(menuWindow, wxT("&Subwindow"));

	menuHelp->Append(wxID_ABOUT, wxT("&About MacMolPlt..."), _T("Learn about MacMolPlt"));
	menuHelp->Append(wxID_HELP, wxT("&MacMolPlt Manual..."), _T("Brief documentation"));
	menuBar->Append(menuHelp, wxT("&Help"));
}

void MolDisplayWin::ClearMenus(void) {
	menuFile->Enable(MMP_NEWFRAME, false);
	menuFile->Enable(wxID_SAVE, false);
	menuFile->Enable(MMP_DELETEFRAME, false);
	menuFile->Enable(MMP_EXPORT, false);
	menuFile->Enable(MMP_EXPORT_PUBLICATION, false);

	menuEdit->Enable(wxID_CUT, false);
	/* menuEdit->Enable(wxID_COPY, false); */
	menuEdit->Enable(MMP_COPYCOORDS, false);
	menuEdit->Enable(MMP_COPYIMAGE, false);
	/* menuEdit->Enable(wxID_CLEAR, false); */

	menuView->Enable(MMP_SHOWMODE, false);
	menuView->Enable(MMP_ANIMATEMODE, false);
	menuView->Enable(MMP_PREVMODE, false);
	menuView->Enable(MMP_NEXTMODE, false);
	menuView->Enable(MMP_OFFSETMODE, false);
	menuView->Enable(MMP_ANIMATEFRAMES, false);

	menuMolecule->Enable(MMP_SETBONDLENGTH, false);
	menuMolecule->Enable(MMP_ENERGYEDIT, false);
	menuMolecule->Enable(MMP_MINFRAMEMOVEMENTS, false);
	menuMolecule->Enable(MMP_DETERMINEPG, false);
	menuMolecule->Enable(MMP_SYMADAPTCOORDS, false);
	menuMolecule->Enable(MMP_INVERTNORMALMODE, false);
}

void MolDisplayWin::AdjustMenus(void) {
	ClearMenus();
	/* menuFile->Enable(wxID_SAVE, Dirty); */
	if (Prefs->ShowAtomicSymbolLabels() && Prefs->ShowAtomNumberLabels())
		menuViewLabels->Check(MMP_BOTHATOMLABELS, true);
	else if (Prefs->ShowAtomicSymbolLabels())
		menuViewLabels->Check(MMP_SHOWATOMLABELS, true);
	else if (Prefs->ShowAtomNumberLabels())
		menuViewLabels->Check(MMP_SHOWATOMNUMBER, true);
	else
		menuViewLabels->Check(MMP_NO_ATOMLABEL, true);

	if (Prefs->DrawWireFrame())
		menuViewStyle->Check(MMP_WIREFRAMEMODE, true);
	else
		menuViewStyle->Check(MMP_BALLANDSTICKMODE, true);

	if (MainData->GetNumFrames() > 1 ) {
		menuFile->Enable(MMP_DELETEFRAME, true);
		menuView->Enable(MMP_ANIMATEFRAMES, true);
		menuMolecule->Enable(MMP_MINFRAMEMOVEMENTS, true);
	}
	if (MainData->GetCurrentFramePtr()->GetFrequencies()) {
		menuView->Enable(MMP_SHOWMODE, true);
		menuView->Enable(MMP_ANIMATEMODE, true);
		menuView->Check(MMP_SHOWMODE, MainData->GetDrawMode());
		if (MainData->GetCurrentFramePtr()->GetFrequencies()->CurrentMode>0) menuView->Enable(MMP_PREVMODE, true);
		if (MainData->GetCurrentFramePtr()->GetFrequencies()->CurrentMode<(MainData->GetCurrentFramePtr()->GetFrequencies()->NumModes-1))
			menuView->Enable(MMP_NEXTMODE, true);
		menuView->Enable(MMP_OFFSETMODE, true);
		menuMolecule->Enable(MMP_INVERTNORMALMODE, true);
	}
}

void MolDisplayWin::OnSaveUpdate(wxUpdateUIEvent& event) {
	event.Enable(Dirty);
}

void MolDisplayWin::OnShowToolbarUpdate(wxUpdateUIEvent& event) {
	event.Check(Prefs->ToolbarShown());
}

void MolDisplayWin::OnShowBuildToolsUpdate(wxUpdateUIEvent& event) {
	event.Check(BuilderTool->IsPaletteVisible());
}

void MolDisplayWin::OnUndoUpdate( wxUpdateUIEvent& event ) {
	event.Enable(mUndoBuffer.undoPossible());
}

void MolDisplayWin::OnRedoUpdate( wxUpdateUIEvent& event ) {
	event.Enable(mUndoBuffer.redoPossible());
}

void MolDisplayWin::OnAddHydrogensUpdate( wxUpdateUIEvent& event ) {
	event.Enable((MainData->GetCurrentFramePtr()->GetNumAtoms() > 0) && InEditMode());
	menuBuild->Enable(MMP_DELETEHYDROGENS, (MainData->GetCurrentFramePtr()->GetNumAtoms() > 0) &&
	                  InEditMode());
}

void MolDisplayWin::OnCleanUpGeometryUpdate(wxUpdateUIEvent & event) {
	// The minimizer does not keep the symmetry that symmetric editing imposes.
	event.Enable(!InSymmetryEditMode() && mmp::CanCleanUpGeometry(*MainData->GetCurrentFramePtr()));
}

void MolDisplayWin::OnShowBondSitesUpdate(wxUpdateUIEvent& event) {
	event.Check(show_bond_sites);
	event.Enable(InEditMode());
}

void MolDisplayWin::OnShowSymmetryEdit(wxUpdateUIEvent& event) {
	event.Check(edit_symmetrically);
	event.Enable(InEditMode());
}

/**
 * This function updates a variety of controls that should be enabled when
 * at least one atom is in the current frame and disabled otherwise.  To
 * register a control with this update function, insert its window ID into
 * the range of IDs this function handles.
 * @param event The update event.
 */
void MolDisplayWin::UpdateAtomsOptions(wxUpdateUIEvent& event) {
	event.Enable(MainData->GetCurrentFramePtr()->GetNumAtoms() > 0);
}

/*!
* wxEVT_UPDATE_UI event handler for wxID_PASTE
 */

void MolDisplayWin::OnPasteUpdate(wxUpdateUIEvent& event) {

	// This function gets triggered on a paste event (actually, a call to
	// CreateFrameSnapShot, which triggers UI updates).  The clipboard is
	// already open there, and it's a mistake to open it twice.
	if (wxTheClipboard->IsOpened()) return;

	event.Enable(false);
	//paste is allowed for empty frames or while in edit mode
	if ((MainData->GetCurrentFramePtr()->GetNumAtoms() == 0)||InEditMode()) {
		if (wxTheClipboard->Open()) {
			if (wxTheClipboard->IsSupported(wxDF_TEXT) ||
				wxTheClipboard->IsSupported(wxDF_UNICODETEXT) ||
			    wxTheClipboard->IsSupported(_("CML"))) {
				event.Enable(true);
			}
			wxTheClipboard->Close();
		}
	}
}
/*!
* wxEVT_UPDATE_UI event handler for Edit menu items
 */

void MolDisplayWin::OnSelectNoneUpdate(wxUpdateUIEvent& event) {
	/* menuEdit->Enable(wxID_CLEAR, mHighliteState && InEditMode()); */
	event.Enable(MainData->GetCurrentFramePtr()->GetNumAtomsSelected() > 0);
}

void MolDisplayWin::OnSelectAllUpdate(wxUpdateUIEvent& event) {
	/* menuEdit->Enable(wxID_CLEAR, mHighliteState && InEditMode()); */
	event.Enable(MainData->GetCurrentFramePtr()->GetNumAtoms() > 0);
}

/**
 * Handles enable/disabling of the Edit -> Delete menu item.  The menu item is
 * enabled when highlighting is in effect and we're in edit mode.
 * @param event The update event.
 **/
void MolDisplayWin::OnDeleteUpdate(wxUpdateUIEvent& event) {
	event.Enable(mHighliteState && InEditMode());
}

void MolDisplayWin::OnAnnotationMarkUpdate( wxUpdateUIEvent& event ) {
	event.Enable(glCanvas->NumberSelectedAtoms()>0);
}
void MolDisplayWin::OnAnnotationLengthUpdate( wxUpdateUIEvent& event ) {
	event.Enable(glCanvas->NumberSelectedAtoms()==2);
}
void MolDisplayWin::OnAnnotationAngleUpdate( wxUpdateUIEvent& event ) {
	event.Enable(glCanvas->NumberSelectedAtoms()==3);
}
void MolDisplayWin::OnAnnotationDihedralUpdate( wxUpdateUIEvent& event ) {
	event.Enable(glCanvas->NumberSelectedAtoms()==4);
}
void MolDisplayWin::OnShowSymOpsUpdate( wxUpdateUIEvent& event ) {
	bool state = false;
	if (MainData->HasInputData()) {
		if (MainData->GetInputData()->Data) {
			GAMESSPointGroup pg = MainData->GetInputData()->Data->GetPointGroup();
			if ((pg > GAMESSPointGroup::GAMESS_C1) && (pg != GAMESSPointGroup::GAMESS_S2N) &&
				(pg < GAMESSPointGroup::GAMESS_TD)) {
				state = true;
			}
		}
	}
	event.Enable(state);
	event.Check(state && Prefs->ShowSymmetryOperators());
}
void MolDisplayWin::OnDeleteAnnotationsUpdate( wxUpdateUIEvent& event ) {
	event.Enable(MainData->GetAnnotationCount() > 0);
}
void MolDisplayWin::OnShowPatternUpdate( wxUpdateUIEvent& event ) {
	event.Enable(!Prefs->DrawWireFrame());
	event.Check(Prefs->Show2DPattern());
}
void MolDisplayWin::OnEFPWireFrameUpdate( wxUpdateUIEvent& event ) {
	event.Enable(MainData->GetFragmentNames().size()>0);
	event.Check(Prefs->ShowEFPWireFrame());
}
void MolDisplayWin::OnAutoRotationUpdate( wxUpdateUIEvent& event ) {
	if (rotate_timer.IsRunning()) {
		event.SetText(wxT("Stop AutoRotation"));
	} else {
		event.SetText(wxT("Start AutoRotation"));
	}
}
void MolDisplayWin::OnShowPointGroupUpdate( wxUpdateUIEvent& event ) {
	event.Enable(false);
	GAMESSPointGroup pg = GAMESSPointGroup::GAMESS_C1;
	int pgOrder = 1;
	if (MainData->HasInputData()) {
		pg = MainData->GetInputData()->Data->GetPointGroup();
		pgOrder = MainData->GetInputData()->Data->GetPointGroupOrder();
	}
	if ((pg < GAMESSPointGroup::GAMESS_C1) || (pg > GAMESSPointGroup::NumberGAMESSPointGroups))
		pg = GAMESSPointGroup::GAMESS_C1;
	wxString pgString;
	const char * pgt = DataGroup::GetGAMESSPointGroupText(pg);
	if ((pg >= GAMESSPointGroup::GAMESS_CNH) && (pg <= GAMESSPointGroup::GAMESS_DN)) {
		if (pgOrder<2) pgOrder = 2;
		menuSetPG->Enable(MMP_POINTGROUPORDER, true);
		menuPGOrder->Check((MMP_PGORDER2+pgOrder-2), true);
		int i=0;
		while (pgt[i]) {
			if (pgt[i] == 'N') {
				wxString temp;
				temp.Printf(wxT("%d"), pgOrder);
				pgString.Append(temp);
			} else {
				pgString.Append((char)(pgt[i]), 1);
			}
			i++;
		}
	} else {
		menuSetPG->Enable(MMP_POINTGROUPORDER, false);
		pgString = wxString(pgt, wxConvUTF8);
	}
	menuPointGroup->Check((MMP_PGC1 + EnumValue(pg) - EnumValue(GAMESSPointGroup::GAMESS_C1)),
						  true);
	event.SetText(pgString);
}
void MolDisplayWin::OnMoleculeCreateLLMPathUpdate( wxUpdateUIEvent& event ) {
	event.Enable(false);
	if (MainData->GetNumFrames() > 1 ) {
		if (MainData->GetCurrentFrame() < MainData->GetNumFrames()) {
			Frame * lFrame = MainData->GetCurrentFramePtr();
			Frame * lnFrame = MainData->GetNextFramePtr();
			if (lFrame->GetNumAtoms() == lnFrame->GetNumAtoms()) {
				bool good = true;
				for (long i=0; i<lFrame->GetNumAtoms(); i++) {
					if (lFrame->GetAtom(i).Type != lnFrame->GetAtom(i).Type) {
						good = false;
						break;
					}
				}
				event.Enable(good);
			}
		}
	}
}
/* Event handler functions */

/* File menu */
void MolDisplayWin::menuFileAppendNewFrame(wxCommandEvent &/*event*/) {
	StopAnimations();
	MainData->AddFrame(10,0);
	ResetAllWindows();
}
void MolDisplayWin::menuFileDeleteFrame(wxCommandEvent &/*event*/) {
	StopAnimations();
	// A snapshot points to its frame, which may be the one that goes
	mUndoBuffer.Clear();
	MainData->DeleteFrame();
	ResetAllWindows();
}
void MolDisplayWin::menuFileImport(wxCommandEvent &/*event*/) {
	StopAnimations();
	//First need to use an open file dialog
	wxString filename = wxFileSelector(wxT("Choose a GAMESS .DAT file to import a $VEC group"));
	//We are looking for $ VEC groups. Scan to see how many are there. If more than 1 the user will
	//have to choose.
	if (!filename.empty()) {
		FILE * myfile = fopen(filename.mb_str(wxConvUTF8), "rb");
		if (myfile == NULL) {
			MessageAlert("Unable to open the selected file!");
		} else {
			BufferFile * Buffer = NULL;
			try {
				Buffer = new BufferFile(myfile, false);
				int vecCount=0;
				while (Buffer->LocateKeyWord("$VEC", 4)) {
					vecCount++;
					Buffer->SkipnLines(1);
				}
				Buffer->SetFilePos(0);
				if (vecCount <= 0) {
					MessageAlert("No $VEC group found in the selected file.");
				} else {
					int targetVec = -1;
					if (vecCount == 1) {
						targetVec = 1;
					} else { //The user must choose the desired one
						ChooseVECgroup * chooser = new ChooseVECgroup(this);
						chooser->SetBuffer(Buffer);
						int rcode = chooser->ShowModal();
						if (rcode == wxID_OK) {
							targetVec = chooser->GetTarget() + 1;
						}
						chooser->Destroy();
					}
					if (targetVec >= 1) {
						Buffer->SetFilePos(0);
						for (int i=0; i<targetVec; i++) {
							if (i>0) Buffer->SkipnLines(1);
							Buffer->LocateKeyWord("$VEC", 4);
						}
						if (Buffer->LocateKeyWord("$VEC", 4)) {
							//Buffer should now have the correct position
							BasisSet * lBasis = MainData->GetBasisSet();
							Frame * lFrame = MainData->GetCurrentFramePtr();
							InputData * lInputData = MainData->GetInputData();
							if (lBasis) {
								long NumFuncs = lBasis->GetNumBasisFuncs(false);
								long SCFType = EnumValue(lInputData->Control->GetSCFType());
								long NumBetaOrbs = 0;
								if (SCFType == EnumValue(TypeOfWavefunction::UHF))
									NumBetaOrbs = NumFuncs;
								else SCFType = 0;
								std::unique_ptr<OrbitalRec> OrbSet;
								try {
									OrbSet = std::make_unique<OrbitalRec>(NumFuncs, NumBetaOrbs,
																		  NumFuncs);
									OrbSet->ReadVecGroup(Buffer, NumFuncs,
														 static_cast<TypeOfWavefunction>(SCFType));
								} catch (const DataError &) {
									MessageAlert("Invalid data encountered while reading $Vec group. Import aborted!");
									OrbSet.reset();
								} catch (const MemoryError &) {
									MessageAlert("Insufficient memory to import $Vec. Aborted!");
									OrbSet.reset();
								} catch (const std::bad_alloc &) {
									MessageAlert("Insufficient memory to import $Vec. Aborted!");
									OrbSet.reset();
								} catch (const FileError &) {
									MessageAlert("Unexpected end of file encountered.");
									OrbSet.reset();
								}
								if (OrbSet) lFrame->AddOrbitalSet(std::move(OrbSet));
							}
						}
					}
				}
			}
			catch (...) {
				MMP_LOG_CAUGHT("importing a $VEC group");
				MessageAlert("An error occurred importing the $VEC group.");
			}
			if (Buffer) delete Buffer;      //Done reading so free up the buffer
			fclose(myfile);
		}
	}
}
enum {
	mmp_bmp=0,
	mmp_png,
	mmp_jpg,
	mmp_gif,
	mmp_tiff,
	mmp_data,
	mmp_mdl,
	mmp_xmol,
	mmp_eneg,
	mmp_vrml,
	mmp_pov,
	mmp_freq,
	mmp_qt,
	mmp_ming
};
void MolDisplayWin::menuFileExportPublication(wxCommandEvent & /*event*/) {
	StopAnimations();
	// The picture shows the view as it is now; a turning molecule waits.
	const bool rotating = rotate_timer.IsRunning();
	if (rotating) rotate_timer.Stop();
	{
		const Scene scene =
			SceneBuilder::BuildForDisplay(*MainData, *Prefs, FragmentDisplayState());
		// The camera of the window, widened to the picture's proportions, so
		// that the picture never cuts off what the window shows.
		const wxSize view = glCanvas->GetClientSize();
		const auto makeCamera = [this, view](int width, int height) {
			Camera camera = glCanvas->MakeCamera(view.x, view.y);
			camera.WidenToAspect(static_cast<float>(width) / height);
			return camera;
		};
		PublicationImageDialog dialog(this, scene, makeCamera, view);
		dialog.ShowModal();
	}
	if (rotating) rotate_timer.Start(33, false);
}

void MolDisplayWin::menuFileExport(wxCommandEvent &/*event*/) {
	wxFileDialog        *fileDlg = NULL;
	ExportOptionsDialog *exportOptionsDlg = NULL;
	wxString   filepath;
	wxMemoryDC memDC;
	wxImage    exportImage;
	wxBitmap  *bmp;
	int animGIFIndex = -1;
	wxString   wildcards(wxT("Windows Bitmap (*.bmp)|*.bmp")
						 wxT("|Portable Network Graphics (*.png)|*.png")
						 wxT("|JPEG (*.jpeg;*.jpg)|*.jpeg;*.jpg")
						 wxT("|GIF (*.gif)|*.gif")
						 wxT("|TIFF (*.tiff)|*.tiff")
						 wxT("|GAMESS $DATA group (*.inp)|*.inp")
						 wxT("|MDL MolFile|*.mol")
						 wxT("|XMOL (*.xyz)|*.xyz")
						 wxT("|Tab delimited Energies (*.txt)|*.txt")
						 wxT("|VRML (*.wrl)|*.wrl")
						 wxT("|POV-Ray (*.pov)|*.pov"));
	bool vibs = false;
	int itemCount = 9;
		//Many of the exports are specific to a single frame so need to make sure a frame animation or a mode animation is stopped.
	StopAnimations();
	itemCount = 11;
	if (MainData->GetCurrentFramePtr()->GetNumberNormalModes() > 0) {
		vibs = true;
		wildcards.Append(wxT("|Frequencies (*.txt)|*.txt"));
		itemCount++;
	}
	if ((MainData->GetNumFrames() > 1)||vibs) {
		wildcards.Append(wxT("|Animated GIF (*.gif)|*.gif"));
		animGIFIndex = itemCount;
		itemCount++;
	}
	int        index = 0;
	int        type  = 0;

	fileDlg = new wxFileDialog(this,
	                           wxT("Export"),
							   wxT(""),
							   wxT(""),
							   wildcards,
							   wxFD_SAVE | wxFD_OVERWRITE_PROMPT);

	if(fileDlg->ShowModal() == wxID_OK) {
		Prefs->CylindersForLines(true);
		filepath = fileDlg->GetPath();
		index    = fileDlg->GetFilterIndex();
		if ((index < mmp_data) || (index == animGIFIndex)) {
			switch(index) {
				case mmp_bmp:
					type = wxBITMAP_TYPE_BMP;
					if(!filepath.Lower().Matches(wxT("*.bmp"))) {
						filepath.Append(wxT(".bmp"));
					}
					break;
				case mmp_png:
					type = wxBITMAP_TYPE_PNG;
					if(!filepath.Lower().Matches(wxT("*.png"))) {
						filepath.Append(wxT(".png"));
					}
					break;
				case mmp_jpg:
					type = wxBITMAP_TYPE_JPEG;
					if(!filepath.Lower().Matches(wxT("*.jpg")) &&
					   !filepath.Lower().Matches(wxT("*.jpeg"))) {

						filepath.Append(wxT(".jpg"));
					}
					break;
				case mmp_gif:
					type = wxBITMAP_TYPE_GIF;
					if(!filepath.Lower().Matches(wxT("*.gif"))) {
						
						filepath.Append(wxT(".gif"));
					}
					break;
				case mmp_tiff:
					type = wxBITMAP_TYPE_TIFF;
					if(!filepath.Lower().Matches(wxT("*.tiff"))) {
						
						filepath.Append(wxT(".tiff"));
					}
					break;
			}
			exportOptionsDlg = new ExportOptionsDialog(this);
			exportOptionsDlg->setFileType(type);
			if (index == animGIFIndex) {
				exportOptionsDlg->EnableModeMovie((MainData->GetCurrentFramePtr()->GetNumberNormalModes() > 0));
				if (MainData->GetNumFrames() > 1) {
					exportOptionsDlg->EnableFrameMovie(true);
					exportOptionsDlg->SetMovieChoice(0);
				} else {
					exportOptionsDlg->EnableFrameMovie(false);
					exportOptionsDlg->SetMovieChoice(1);
				}
			}
			if(exportOptionsDlg->ShowModal() == wxID_OK) {
				if (index == animGIFIndex) {
					WriteGIFMovie(filepath, exportOptionsDlg);
				} else
				{
					bmp = new wxBitmap(exportOptionsDlg->getWidth(),
																   exportOptionsDlg->getHeight());
					memDC.SelectObject(*bmp);
					Prefs->SetLineWidth(exportOptionsDlg->getImageRatio());
					const bool rendered = glCanvas->GenerateHiResImageForExport(&memDC);
					Prefs->SetLineWidth(1);
					if (!rendered) {
						// The user has been told; write no file.
						memDC.SelectObject(wxNullBitmap);
					} else {
					exportImage = bmp->ConvertToImage();
					if(exportOptionsDlg->getTransparency()) {
						// This gets really hairy, since there isn't a good way to
						// determine what the actual value of the background color
						// ends up being after it's pumped through both GL and WX.
						//
						// In the end we just compare our "ideal" value with the
						// upper left corner of the image.  If the two are
						// reasonably close, we use the value from the corner.

						RGBColor *bgColor = Prefs->GetBackgroundColorLoc();
						unsigned char red, green, blue;
						short dRed, dGreen, dBlue;

						red = exportImage.GetRed(0, 0);
						green = exportImage.GetGreen(0, 0);
						blue = exportImage.GetBlue(0, 0);

						dRed = (short) abs((short)((bgColor->red) >> 8) - red);
						dGreen = (short) abs((short)((bgColor->green) >> 8) - green);
						dBlue = (short) abs((short)((bgColor->blue) >> 8) - blue);

						if(dRed < 3 && dGreen < 3 && dBlue < 3) {
							exportImage.SetMaskColour(red, green, blue);
						}
					}
					if (type == wxBITMAP_TYPE_GIF) {
						wxQuantize::Quantize(exportImage, exportImage);
						if (exportImage.HasAlpha()) {
							exportImage.ConvertAlphaToMask();
						}
					}
					exportImage.SaveFile(filepath, (wxBitmapType) type);
					memDC.SelectObject(wxNullBitmap); // bmp has now been
					}
				}									  // destroyed.
			}
			exportOptionsDlg->Destroy();
		}
		else {
			FILE *currFile = NULL;

			if((currFile = fopen(filepath.mb_str(wxConvUTF8), "wb")) != NULL) {
				BufferFile *buffer = NULL;
				try {
					buffer = new BufferFile(currFile, true);

					bool AllFrames = false;
					switch (index) {
						case mmp_data:
							if (MainData->GetNumFrames()>1) {
								AllFrames = (wxMessageBox(wxT("Should all geometries (frames) be included\?"),
														  wxT(""), wxYES_NO | wxICON_QUESTION) == wxYES);
							}
							mmp::WriteGamessData(*buffer, *MainData, *Prefs, AllFrames);
							break;
						case mmp_mdl:
							mmp::WriteMDLMol(*buffer, *MainData, *Prefs);
							break;
						case mmp_xmol:
						{
							if (MainData->GetNumFrames()>1) {
								AllFrames = (wxMessageBox(wxT("Should all geometries (frames) be included\?"),
														  wxT(""), wxYES_NO | wxICON_QUESTION) == wxYES);
							}
							bool AllModes = false;
							bool AnimateMode = false;
							if (!AllFrames && MainData->GetCurrentFramePtr()->GetFrequencies()) {
								if (MainData->GetCurrentFramePtr()->GetFrequencies()->GetNumModes() > 1) {
									AllModes = (wxMessageBox(wxT("Should all normal modes be included\?"),
															  wxT(""), wxYES_NO | wxICON_QUESTION) == wxYES);
								}
								if (!AllModes && (MainData->GetCurrentFramePtr()->GetFrequencies()->GetNumModes() > 0)) {
									AnimateMode = (wxMessageBox(wxT("Would you like to include data to animate the current normal mode\?"),
															 wxT(""), wxYES_NO | wxICON_QUESTION) == wxYES);
								}
							}
							mmp::WriteXYZ(*buffer, *MainData, *Prefs, AllFrames, AllModes, AnimateMode);
						}
							break;
						case mmp_eneg:
							if (MainData->GetNumFrames()>1) {
								AllFrames = (wxMessageBox(wxT("Should all geometries (frames) be included\?"),
														  wxT(""), wxYES_NO | wxICON_QUESTION) == wxYES);
							}
							mmp::WriteTabbedEnergies(*buffer, *MainData, *Prefs, AllFrames);
							break;
						case mmp_vrml:
							mmp::WriteVRML(*buffer, *MainData, *Prefs);
							break;
						case mmp_pov:
							mmp::WritePOVRay(*buffer, *MainData, *Prefs);
							break;
						case mmp_freq:
							mmp::WriteFrequencies(*buffer, *MainData);
							break;
					}
				} catch (const MemoryError &) {
					MessageAlert("Not enough memory to open the file for writing.");
				} catch (const FileError & e) {
					MMP_LOG_ERROR("Export: %s", e.what());
					MessageAlert("Error attempting to write file.");
				}
				if(buffer) {
					delete buffer;
				}
				fclose(currFile);
			} else {
				MessageAlert("Unable to open the file for output.");
			}
		}
		Prefs->CylindersForLines(false);
	}

	fileDlg->Destroy();
}

void MolDisplayWin::menuFileOpen(wxCommandEvent &event) {
	//Its possible we could handle this here if the current data is empty?
	//On the Mac Open always opens a new window
#ifndef __WXMAC__
	if (!Dirty && (MainData->GetNumFrames() == 1) && (MainData->GetMaximumAtomCount() == 0)) {
		//First need to use an open file dialog
		wxString filename = wxFileSelector(wxT("Choose a file to open"),
										   wxT(""), wxT(""), wxT(""),
										   wxT("*.*"),
										   wxFD_OPEN,
										   this);
		//If the user chooses a file, create a window and have it process it.
		if (!filename.IsEmpty()) {
			//An empty window defaults to edit mode with the toolbar active
			//but once we open a file we should default to non-edit mode and hide the toolbar
			if (Prefs->ToolbarShown()) {
				ShowToolbar(false);
			}
			//Ok we have a problem. Abort open can't close the last window!
			long r = OpenFile(filename);
			if (r>0) {
				SetTitle(filename);
			}
	//      if (r>0) temp->Show(true);
		}
	} else
#endif
		//otherwise just skip the event to pass it up the chain to the app handler
		event.Skip();
}
void MolDisplayWin::menuFileAddFramesFromFile(wxCommandEvent &/*event*/) {
	/* Add the data from one or more files to the existing file. */
	wxFileDialog fileDlg(this,
						_T("Choose a file(s) containing points to be appended to the currently open file."),
						wxT(""), wxT(""), _T("*.*"),
							   wxFD_OPEN | wxFD_MULTIPLE);
	
	if(fileDlg.ShowModal() == wxID_OK) {
		wxArrayString paths;
		fileDlg.GetPaths(paths);
		AppendFramesOptions * optDlg = new AppendFramesOptions(this);
		optDlg->SetSkip(Prefs->GetDRCSkip());
		optDlg->SetupItems();
		if (optDlg->ShowModal() == wxID_OK) {
			Prefs->SetDRCSkip(optDlg->GetSkip());
			//Loop over the filenames in the path list.
			for (size_t i=0; i<paths.GetCount(); i++) {
				OpenFile(paths.Item(i), optDlg->GetOffset(), optDlg->GetFlip(), true);
			}
		}
		optDlg->Destroy();
	}
}

void MolDisplayWin::menuFileSave(wxCommandEvent &event) {
	if(!currFilePath.IsEmpty()) {
		FILE *currFile = NULL;
		BufferFile *buffer = NULL;

		if((currFile = fopen(currFilePath.mb_str(wxConvUTF8), "wb")) == NULL) {
			MessageAlert("Unable to access the file.");
			return;
		}
		try {
			buffer = new BufferFile(currFile, true);
		}
		//catch (std::bad_alloc) {//Out of memory error
		//if (!append)
		//AbortOpen("Not enough memory to open the file. Aborted!");
		//}
		catch (const MemoryError &) {
			MessageAlert("Not enough memory to open the file for writing.");
		}
		//catch (UserCancel) {
			//if (!append)
				//AbortOpen("File open canceled by user");
		//}
	//  catch (DataError Error) {//Error parsing the file data
	//      if (!Error.ErrorSet())  Window->AbortOpen(21);
	//      else {
	//          Error.WriteError();
	//          delete Window; Window = NULL;
	//      }
	//  }
		//Some kind of File system related error
		//catch (FileError Error) { Error.WriteError();
			//if (!append) AbortOpen(NULL);}
		//catch (...) { 
			//if (!append)
				//AbortOpen("Unknown error reading the selected file. File open aborted.");
		//}

		if(buffer) {
			UpdateWindowData();
			try {
				MainData->WriteCMLFile(buffer, Prefs, &winData, true, true);
				buffer->Flush();
				Dirtify(false);
			} catch (const FileError & e) {
				MMP_LOG_ERROR("Saving: %s", e.what());
				MessageAlert("Error attempting to write file.");
			}
			delete buffer;
		}
		fclose(currFile);
	}
	else {
		menuFileSave_as(event);
	}
}

void MolDisplayWin::menuFileSave_as(wxCommandEvent &/*event*/) {
	FILE *currFile = NULL;
	BufferFile *buffer = NULL;
	wxString filePath;

	filePath = wxFileSelector(wxT("Save As"), wxT(""), wxT(""), wxT(""),
							  wxT("CML Files (*.cml)|*.cml"),
							  wxFD_SAVE | wxFD_OVERWRITE_PROMPT,
							  this);

	if(!filePath.IsEmpty()) {
		bool written = true;
		if((currFile = fopen(filePath.mb_str(wxConvUTF8), "wb")) == NULL) {
			MessageAlert("Unable to access the file.");
			return;
		}
		try {
			UpdateWindowData();
			buffer = new BufferFile(currFile, true);
			MainData->WriteCMLFile(buffer, Prefs, &winData, true, true);
			buffer->Flush();
			Dirtify(false);
		}
		//catch (std::bad_alloc) {//Out of memory error
		//if (!append)
		//AbortOpen("Not enough memory to open the file. Aborted!");
		//}
		catch (const MemoryError &) {
			MessageAlert("Not enough memory to open the file for writing.");
		} catch (const FileError & e) {
			MMP_LOG_ERROR("Saving: %s", e.what());
			MessageAlert("Error attempting to write file.");
			written = false;
		}
		//catch (UserCancel) {
			//if (!append)
				//AbortOpen("File open canceled by user");
		//}
	//  catch (DataError Error) {//Error parsing the file data
	//      if (!Error.ErrorSet())  Window->AbortOpen(21);
	//      else {
	//          Error.WriteError();
	//          delete Window; Window = NULL;
	//      }
	//  }
		//Some kind of File system related error
		//catch (FileError Error) { Error.WriteError();
		//if (!append) AbortOpen(NULL);}
		//catch (...) { 
			//if (!append)
				//AbortOpen("Unknown error reading the selected file. File open aborted.");
		//}
		if(buffer) {
			delete buffer;
		}
		if (!written) { // keep the old name and the unsaved changes
			fclose(currFile);
			return;
		}
		currFilePath = filePath;
		wxFileName fn(filePath);
		SetTitle(fn.GetFullName());
		fclose(currFile);
		//update the window titles for any open subwindows
		if (bondsWindow) {
			bondsWindow->UpdateWindowTitle();
		}
		if (coordsWindow) {
			coordsWindow->UpdateWindowTitle();
		}
		if (energyPlotWindow) {
			energyPlotWindow->UpdateWindowTitle();
		}
		if (frequenciesWindow) {
			frequenciesWindow->UpdateWindowTitle();
		}
		if (spectraWindow) {
			spectraWindow->UpdateWindowTitle();
		}
		if (fragmentsWindow) {
			fragmentsWindow->UpdateWindowTitle();
		}
		if (orbitalsWindow) {
			orbitalsWindow->UpdateWindowTitle();
		}
		if (zMatrixWindow) {
			zMatrixWindow->UpdateWindowTitle();
		}
		if (transitionStateWindow) {
			transitionStateWindow->UpdateWindowTitle();
		}
		if (confirmTransitionWindow) {
			confirmTransitionWindow->UpdateWindowTitle();
		}
		if (inputBuilderWindow) {
			inputBuilderWindow->UpdateWindowTitle();
		}
		if (surfacesWindow) {
			surfacesWindow->UpdateWindowTitle();
		}
		if (zMatCalcDlg) {
			zMatCalcDlg->UpdateWindowTitle();
		}
		if (prefsDlg) {
			prefsDlg->UpdateWindowTitle();
		}
	}
}


void MolDisplayWin::menuFileClose(wxCommandEvent &/*event*/) {
	Close();
}

void MolDisplayWin::FileClose(wxCloseEvent &event) {
	bool canVeto = event.CanVeto();
	//First we should check to see if a save is needed which could abort the close
	if (Dirty && Prefs->GetPrompt4Save()) {
		//prompt the user to see if they want the file saved
		//Note the message should be slightly different if we can't abort the close
		int style = wxYES_NO | wxICON_QUESTION;
		if (canVeto) style = style | wxCANCEL;
		wxString fileText = wxT("The file ");
		fileText += GetTitle();
		fileText += wxT(" has unsaved changes.");
		int r = wxMessageBox(wxT("Do you wish to save the current data and customizations before closing?"),
							 fileText, style, this);
		if (r == wxCANCEL) {
			event.Veto(true);
			return;
		} else if (r == wxYES) {
			//process the save
			wxCommandEvent temp;
			menuFileSave(temp);
			if (Dirty) {//Dirty should be false if the save was successful
				event.Veto(true);
				return;
			}
		}
	}
	//A calculation started from the input builder may keep the window open
	if (inputBuilderWindow && !inputBuilderWindow->ConfirmClose(canVeto)) {
		event.Veto(true);
		return;
	}
	//Close all of the subwindows before the main window
	if (bondsWindow) {
		CloseBondsWindow();
	}
	if (coordsWindow) {
		CloseCoordsWindow();
	}
	if (energyPlotWindow) {
		CloseEnergy_plotWindow();
	}
	if (frequenciesWindow) {
		CloseFrequenciesWindow();
	}
	if (spectraWindow) {
		CloseSpectraWindow();
	}
	if (fragmentsWindow) {
		CloseFragmentsWindow();
	}
	if (orbitalsWindow) {
		CloseOrbitalsWindow();
	}
	CloseZMatrixWindow();
	CloseTransitionStateWindow();
	CloseConfirmTransitionWindow();
	if (inputBuilderWindow) {
		CloseInputBuilderWindow();
	}
	if (surfacesWindow) {
		CloseSurfacesWindow();
	}
	if (zMatCalcDlg) {
		CloseZMatrixCalc();
	}
	if (prefsDlg) {
		ClosePrefsWindow();
	}
	MpApp & app = wxGetApp();
	//Once we decide to close the window it may be system dependant whether we 
	//leave an empty window up. On the Mac the window is always destroyed.
#ifndef __WXMAC__
/*  if ((app.WindowCount() <= 1) && canVeto) {  
		//This is the last window! Clear it out, but leave it open
		delete MainData;
		MainData = new MoleculeData(this);
		delete Prefs;
		Prefs = new WinPrefs;
		*Prefs = *gPreferences;
		Dirty = false;
		SetTitle(wxT("Untitled"));
		SetName(wxT("Untitled"));
		event.Veto(true);
		return;
	}*/
#endif
	app.destroyMainFrame(this);
	//Freeze();
	Destroy();
}

void MolDisplayWin::menuFilePage_setup(wxCommandEvent &/*event*/) {
	wxPrintData     *tempPrintData     = new wxPrintData;
	wxPageSetupData *tempPageSetupData = new wxPageSetupData;

	(*tempPageSetupData) = *tempPrintData;
	
	wxPageSetupDialog pageSetupDialog(this, tempPageSetupData);

	if(pageSetupDialog.ShowModal() == wxID_OK) {
		(*tempPageSetupData) = pageSetupDialog.GetPageSetupData();
		if(pageSetupData != NULL) delete pageSetupData;
		pageSetupData = tempPageSetupData;

		(*tempPrintData) = pageSetupData->GetPrintData();
		if(printData != NULL) delete printData;
		printData = tempPrintData;
	}
	else {
		delete tempPageSetupData;
		delete tempPrintData;
	}
}

void MolDisplayWin::menuFilePrintOptions(wxCommandEvent &/*event*/) {
	//throw up a mini dialog to handle some app specific printing options
	PrintOptions * po = new PrintOptions(this);
	po->ShowModal();
	po->Destroy();
	Dirtify();
}

void MolDisplayWin::menuFilePrint_preview(wxCommandEvent &event) {
	if (printData == NULL || pageSetupData == NULL) menuFilePage_setup(event);
	if (printData == NULL || pageSetupData == NULL) return;

	StopAnimations();
	wxPrintDialogData printDialogData(*printData);
	wxString title(_T("MacMolPlt printout"));
	wxPrintPreview * preview = new wxPrintPreview(new MolPrintOut(this, title),
												  new MolPrintOut(this, title),
												  &printDialogData);
	if (!preview->Ok()) {//failure to create the print preview
		delete preview;
		wxLogMessage(_("Unable to create the print preview dialog. Aborted!"));
		return;
	}
	wxPreviewFrame * frame = new wxPreviewFrame(preview, this, _T("wxMacMolPlt print preview"),
												wxPoint(100,100), wxSize(600,650));
	frame->Centre(wxBOTH);
	frame->Initialize();
	frame->Show();
}

void MolDisplayWin::menuFilePrint(wxCommandEvent &event) {
	if (printData == NULL || pageSetupData == NULL) menuFilePage_setup(event);
	if (printData == NULL || pageSetupData == NULL) return;
	
	StopAnimations();
	wxPrintDialogData printDialogData(*printData);
	wxPrinter printer(&printDialogData);
	wxString title(_T("MacMolPlt printout"));
	MolPrintOut printout(this, title);
	if (!printer.Print(this, &printout, true)) {
		if (wxPrinter::GetLastError() == wxPRINTER_ERROR) {
			MessageAlert("The printing attempt failed...");
		}
		//otherwise the user canceled printing...
	} else {
		//save off the print data from a successful job
		(*printData) = printer.GetPrintDialogData().GetPrintData();
	}
	glCanvas->Draw();

}

MolPrintOut::MolPrintOut(MolDisplayWin * parent, wxString & title) :
	wxPrintout(title) {
	Parent = parent;
}

void MolPrintOut::GetPageInfo(int *minPage, int *maxPage, int *selPageFrom, int *selPageTo) {
	*minPage = 1;
	*maxPage = 1;
	*selPageFrom = 1;
	*selPageTo = 1;
}

bool MolPrintOut::HasPage(int pageNum) {
	return (pageNum == 1);
}

bool MolPrintOut::OnBeginDocument(int startPage, int endPage) {
	if (!wxPrintout::OnBeginDocument(startPage, endPage))
		return false;
	return true;
}

bool MolPrintOut::OnPrintPage(int page) {
	if (page != 1) return false;
	wxDC * dc = GetDC();
    if (dc) {

#ifdef __WXMAC__
		// Preview has a different scale, which I don't quite get.
		if (!IsPreview()) {
			MapScreenSizeToDevice();
		}
		/* dc->SetBrush(*wxLIGHT_GREY_BRUSH); */
#endif

		wxSize dcp = dc->GetPPI();
		int sh, sw;
		GetPPIScreen(&sw, &sh);
		float scale = (float)dcp.GetWidth()/ (float)sw;
		return Parent->PrintGL(dc, scale);
	}
	return false;
}

bool MolDisplayWin::PrintGL(wxDC * dc, const float & sFactor) {
	float scaleFactor = sFactor;
	BeginOperation();
	ProgressInd->ChangeText("Generating Hi-res image");
	Prefs->CylindersForLines(true);
	if (Prefs->GetFitToPage()) {
		int screenWidth, screenHeight;
		glCanvas->GetSize(&screenWidth, &screenHeight);
		float wRatio = ((float) screenWidth)/((float) screenHeight);
		int pageWidth, pageHeight;
		dc->GetSize(&pageWidth, &pageHeight);
		float pRatio = ((float) pageWidth)/((float) pageHeight);
		if (wRatio >= pRatio) { //base scaleup on page width
			scaleFactor = ((float) pageWidth)/((float) screenWidth);
		} else {    //base scaleup on page height
			scaleFactor = ((float) pageHeight)/((float) screenHeight);
		}
	}
	int scale = scaleFactor;
	if (scale < 1) scale = 1;
	Prefs->SetLineWidth(scale);
	const bool rendered = glCanvas->GenerateHiResImage(
		dc, scaleFactor, ProgressInd.get(), Prefs->GetCenterOnPage(), Prefs->GetFramePage());
	Prefs->SetLineWidth(1);
	Prefs->CylindersForLines(false);
	FinishOperation();
	return rendered;
}
/* Edit menu */

void MolDisplayWin::menuEditUndo(wxCommandEvent &/*event*/) {
	if (mUndoBuffer.GetPosition() == mUndoBuffer.GetOperationCount()) {
		CreateFrameSnapShot();
		mUndoBuffer.SetPosition(mUndoBuffer.GetOperationCount()-1);
	}
	mUndoBuffer.UndoOperation();
	mHighliteState = false;
	for (long i=0; i<MainData->GetCurrentFramePtr()->GetNumAtoms(); i++) {
		if (MainData->GetCurrentFramePtr()->GetAtom(i).GetSelectState()) {
			mHighliteState = true;
			break;
		}
	}
	ResetModel(false);
	AtomsChanged(true, false);

	menuEdit->UpdateUI(); // force accelerators to reenable
}

void MolDisplayWin::menuEditRedo(wxCommandEvent &/*event*/) {
	mUndoBuffer.RedoOperation();
	mHighliteState = false;
	for (long i=0; i<MainData->GetCurrentFramePtr()->GetNumAtoms(); i++) {
		if (MainData->GetCurrentFramePtr()->GetAtom(i).GetSelectState()) {
			mHighliteState = true;
			break;
		}
	}
	ResetModel(false);
	AtomsChanged(true, false);

	menuEdit->UpdateUI(); // force accelerators to reenable
}

void MolDisplayWin::menuEditCut(wxCommandEvent &/*event*/) {
}

void MolDisplayWin::menuEditCopy(wxCommandEvent &/*event*/) {
	StopAnimations();
	CopyXYZ();
}

void MolDisplayWin::CopyXYZ() {
	auto comp = std::make_unique<wxDataObjectComposite>();
	const std::string xyz = mmp::XYZText(*MainData->GetCurrentFramePtr(), mHighliteState);
	comp->Add(new wxTextDataObject(wxString::FromUTF8(xyz)), true); // takes ownership

	//Next add a CML version for internal pasting, which keeps the bonds
	try {
		//First get the size needed for the buffer
		BufferFile sizer(static_cast<char *>(NULL), 0);
		sizer.SetOutput(false); //no actual writing, just keep track of the total size
		std::string CML(MainData->WriteCMLFile(&sizer, Prefs, NULL, false, true), '\0');
		BufferFile buffer(CML.data(), static_cast<long>(CML.size()));
		MainData->WriteCMLFile(&buffer, Prefs, NULL, false, true);
		comp->Add(new wxCMLDataObject(std::move(CML)), false); // takes ownership
	} catch (const MemoryError &) {
		MMP_LOG_CAUGHT("copying the molecule as CML");
	} catch (const FileError &) { //This shouldn't happen
		MMP_LOG_CAUGHT("copying the molecule as CML");
	}

	if (wxTheClipboard->Open()) {
		wxTheClipboard->SetData(comp.release()); // takes ownership
		wxTheClipboard->Close();
	}
}

void MolDisplayWin::menuEditCopyImage(wxCommandEvent & /*event*/) {
	StopAnimations();
	const wxImage canvasImage = glCanvas->getImage(0, 0);
	if (!canvasImage.IsOk()) {
		wxLogError(_("Unable to render the image: the graphics driver does not "
					 "support offscreen rendering."));
		return;
	}
	if (wxTheClipboard->Open()) {
		wxTheClipboard->SetData(new wxBitmapDataObject(canvasImage)); // takes ownership
		wxTheClipboard->Close();
	}
}

void MolDisplayWin::menuEditCopyCoordinates(wxCommandEvent &/*event*/) {
	StopAnimations();
	CopyCoordinates(0);
}
void MolDisplayWin::CopyCoordinates(short ctype) const {
	//Now copy the coords
	Frame *     lFrame = MainData->GetCurrentFramePtr();
	wxString textBuffer;
	
	try {
		if (ctype == 0) {	// GAMESS style atomic_symbol  atomic_number  x  y  z
			wxString    Label;
			for (long iatm=0; iatm<lFrame->GetNumAtoms(); iatm++) {
				if (mHighliteState && !lFrame->GetAtom(iatm).GetSelectState()) continue;
				Label = AtomLabel(Prefs, lFrame->GetAtom(iatm).GetType()-1);
				textBuffer.Append(Label);
				Label.Printf(wxT("   %5.1f  %13.8f  %13.8f  %13.8f\r"),
								 (float) (lFrame->GetAtom(iatm).GetType()), 
								 lFrame->GetAtom(iatm).Position.x, lFrame->GetAtom(iatm).Position.y,
								 lFrame->GetAtom(iatm).Position.z);
				textBuffer.Append(Label);
			}
		} else if (ctype == 1) {	// GAMESS style z-matrix
			//Make a guess for the Handle size based on the # of atoms and the line format
			long datalength = lFrame->GetNumAtoms()*70*sizeof(char);
			char * lText = new char[datalength+1];
			//Create a bufferFile object to protect the text buffer from overrun
			BufferFile *Buffer = new BufferFile(lText, datalength);

			Internals * IntCoords = MainData->GetInternalCoordinates();
			if (IntCoords) IntCoords->WriteCoordinatesToFile(Buffer, MainData, Prefs);

			lText[Buffer->GetFilePos()] = '\0';
			textBuffer = wxString(lText, wxConvUTF8);
			delete Buffer;
			delete[] lText;
		}
	}
	catch (...) {   //The buffer length was probably exceeded, since this shouldn't happen
		MMP_LOG_CAUGHT("copying the coordinates");
		return; // leaves the clipboard as it was rather than with part of the text
	}
	//Put the text onto the clipboard
	if (wxTheClipboard->Open()) {
		wxTheClipboard->SetData(new wxTextDataObject(textBuffer));
		wxTheClipboard->Close();
	}
}

void MolDisplayWin::menuEditPaste(wxCommandEvent &/*event*/) {
	StopAnimations();
	if (wxTheClipboard->Open()) {
		if (wxTheClipboard->IsSupported(_("CML"))) {
			wxCMLDataObject cmlObject;
			if (wxTheClipboard->GetData(cmlObject)) {
				std::string & CML = cmlObject.GetCML();
				if (!CML.empty()) {
					BeginOperation();
					try {
						if ((MainData->GetNumFrames() > 1)||InEditMode()) {
							MoleculeData *	tdatap = new MoleculeData(this);
							if (!tdatap) return;
							BufferFile * Buffer = new BufferFile(CML.data(), CML.size());
							if (tdatap->OpenCMLFile(Buffer, Prefs, NULL, ProgressInd.get(), false,
													false)) {
								if (InEditMode()) {
									CreateFrameSnapShot();
									//In builder mode copy the selected atoms over
									bool CopyAllAtoms = true;
									for (long i=0; i<tdatap->GetCurrentFramePtr()->GetNumAtoms(); i++) {
										if (tdatap->GetCurrentFramePtr()->GetAtom(i).GetSelectState()) {
											CopyAllAtoms = false;
											break;
										}
									}
									long initialAtomCount = MainData->GetCurrentFramePtr()->GetNumAtoms();
									for (long i=0; i<tdatap->GetCurrentFramePtr()->GetNumAtoms(); i++) {
										if (CopyAllAtoms || tdatap->GetCurrentFramePtr()->GetAtom(i).GetSelectState()) {
											MainData->NewAtom(tdatap->GetCurrentFramePtr()->GetAtom(i), false);
										}
									}
									for (long i=0; i<initialAtomCount; i++) {
										MainData->GetCurrentFramePtr()->SetAtomSelection(i, false);
									}
									for (long i=initialAtomCount; i<MainData->GetCurrentFramePtr()->GetNumAtoms(); i++) {
										MainData->GetCurrentFramePtr()->SetAtomSelection(i, true);
									}
									MainData->AtomAdded();//update global structures after all atoms are added
									if (Prefs->GetAutoBond())
										MainData->GetCurrentFramePtr()->SetBonds(Prefs, false,
																				 ProgressInd.get());
									mHighliteState = true;
								} else {
									MainData->ReplaceCurrentFrame(*tdatap);
								}
							}
							if (Buffer) delete Buffer;
							delete tdatap;
						} else {
							BufferFile * Buffer = new BufferFile(CML.data(), CML.size());
							if (MainData->OpenCMLFile(Buffer, Prefs, NULL, ProgressInd.get(), true,
													  true)) {
								//if (MainData->OpenCMLFile(Buffer, Prefs, &tempData, true)) {
								//				FileSave = 1;
							}
							if (Buffer) delete Buffer;
						}
					} catch (const MemoryError &) {
						MessageAlert("Insufficient memory to complete the paste!");
						Close();
						return;
					} catch (const DataError &) {
						MessageAlert("Invalid data encountered!");
						Close();
						return;
					}
					FinishOperation();
					MainData->ResetRotation();
					FrameChanged();
				}
			}
			wxTheClipboard->Close();
		} else if (true) {
	//	} else if (wxTheClipboard->IsSupported(wxDF_TEXT)) {
			wxTheClipboard->Close();
			PasteText();
		} else
			wxTheClipboard->Close();
	}
}
void MolDisplayWin::PasteText(void) {
	StopAnimations();
	//relax this restriction later (while in build mode)
	if ((MainData->GetCurrentFramePtr()->GetNumAtoms() != 0)&&!InEditMode()) return;    //Do not allow pasting if there are already atoms in this frame
	if (wxTheClipboard->Open()) {
		if (wxTheClipboard->IsSupported(wxDF_TEXT)||
			wxTheClipboard->IsSupported(wxDF_UNICODETEXT)) {
			if (InEditMode()) CreateFrameSnapShot();
			long        iline = 0;
			int			test, Type;
			CPoint3D    Position, offset;
			long initialAtomCount = MainData->GetCurrentFramePtr()->GetNumAtoms();
			
			wxTextDataObject data;
			wxTheClipboard->GetData(data);
			wxString text = data.GetText();
			std::string tbuf(text.ToAscii());
			//Clean up the unicode to 7 bit ASCII conversion. WX replaces anything non
			//7-bit with an '_' so convert those into line feeds as the only possible guess.
			std::replace(tbuf.begin(), tbuf.end(), '_', '\n');
			BufferFile * TextBuffer=NULL;
			try {
				TextBuffer = new BufferFile(tbuf.data(), tbuf.size());
				if ((MainData->GetNumFrames() == 1)&&(MainData->GetCurrentFramePtr()->GetNumAtoms()==0)) {
					//If this is the only frame, make sure it is init'ed
					{
						Matrix4D initial_rotation;
						InitRotationMatrix(initial_rotation);
						MainData->SetRotationMatrix(initial_rotation);
					}
				}
				long NumLines = TextBuffer->GetNumLines(-1);
				// There may be up to NumLines atoms so dimension memory accordingly
				if (!MainData->SetupFrameMemory(NumLines+initialAtomCount, 0)) {
					delete TextBuffer;
					wxTheClipboard->Close();
					return;
				}
				
				/*Now interpret each of the lines*/
				for (iline=0; iline < NumLines; iline++) {
					char LineText[kMaxLineLength];
					
					TextBuffer->GetLine(LineText);
					//Parse the current line: All values will be set in place if the
					//parse is successful (test will return (-) if not). Normal modes
					//shouldn't be pasted so pass in 0 for Mode.
					test = ParseCartLine(LineText, &Type,&Position, &offset, 0);
					if (test > 0) { /*something was wrong with this line so skip it*/
						
						if ((Type > 255)&&(((Type - 255) < 1)||((Type - 255) > NumLines))) break;
						MainData->NewAtom(Type, Position, false);
						//A special atom was entered, store its offset (with the atom it belongs to).
						if ((Type > 115)&&!MainData->GetCurrentFramePtr()->AddSpecialAtom(offset, MainData->GetCurrentFramePtr()->GetNumAtoms()-1)) break;
					}
				}
				MainData->AtomAdded();
				//Done with the text handle so unlock it
				delete TextBuffer;
			}
			catch (...) {
				//Hmm there was a failure in the paste - what should we do to cleanup?
				// Carry on: the atoms added before the failure stay.
				MMP_LOG_CAUGHT("pasting atoms from text");
				if (TextBuffer) delete TextBuffer;
			}

			if (iline == 0) {   /*No atoms were found so clear the memory I just allocated*/
				wxTheClipboard->Close();
				return;
			}

			//If there were special atoms found turn on drawing by default
			if (!MainData->GetCurrentFramePtr()->GetSpecialAtomOffsets().empty()) MainData->SetSpecialAtomDrawMode(true);

			for (long i=0; i<initialAtomCount; i++) {
				MainData->GetCurrentFramePtr()->SetAtomSelection(i, false);
			}
			for (long i=initialAtomCount; i<MainData->GetCurrentFramePtr()->GetNumAtoms(); i++) {
				MainData->GetCurrentFramePtr()->SetAtomSelection(i, true);
			}
			if (Prefs->GetAutoBond())
				MainData->GetCurrentFramePtr()->SetBonds(Prefs, false, ProgressInd.get());
			//Now reset the display to take into account the new atoms
			if (initialAtomCount == 0) {
				MainData->CenterModelWindow();
				if (MainData->GetMaxSize() > 0.1) MainData->SetMoleculeSize(2.0*MainData->GetMaxSize());
				MainData->ResetRotation();
			} else {
				mHighliteState = true;
			}
			FrameChanged();
		}
		wxTheClipboard->Close();
	}
}

void MolDisplayWin::menuEditClear(wxCommandEvent &/*event*/) {
	DeleteSelected();
}

void MolDisplayWin::menuEditSelectAll(wxCommandEvent &/*event*/) {

	// Select each atom in the current frame and update.
	SetHighliteMode(true);
	for (int i = 0; i < MainData->GetCurrentFramePtr()->GetNumAtoms(); i++) {
		MainData->GetCurrentFramePtr()->SetAtomSelection(i, true);
	}
	SelectionChanged(true);
	UpdateModelDisplay();

	menuEdit->UpdateUI(); // force accelerators to reenable

}

void MolDisplayWin::menuEditSelectNone(wxCommandEvent &/*event*/) {

	// Deselect each atom in the current frame and update.
	MainData->GetCurrentFramePtr()->resetAllSelectState();
	SetHighliteMode(false);
	SelectionChanged(true);
	UpdateModelDisplay();

	menuEdit->UpdateUI(); // force accelerators to reenable

}

void MolDisplayWin::menuBuilderShowToolbar(wxCommandEvent &event) {

	ShowToolbar(event.IsChecked());

}

void MolDisplayWin::ShowToolbar(bool enable) {

	bool needs_change;

	Prefs->SetToolbarShown(enable);

	needs_change = Prefs->ToolbarShown() == (toolbar == NULL);
	if (!needs_change) {
		return;
	}

	if (Prefs->ToolbarShown()) {
		toolbar = CreateToolBar(wxTB_HORIZONTAL | wxTB_FLAT | wxTB_TEXT);

		//The original plain xpms
#include "xpms/view.xpm"
#include "xpms/rect_lasso.xpm"
#include "xpms/hand.xpm"

		wxStandardPathsBase& gStdPaths = wxStandardPaths::Get();
		wxString pathname = gStdPaths.GetResourcesDir();
		// toolbar->SetMargins(5,5);
		toolbar->SetToolBitmapSize(wxSize(16, 15));

		wxBitmap enabled_bmp;
		wxBitmap enabled_bmp2;

//		enabled_bmp = wxBitmap(view_xpm);
		if (! enabled_bmp.LoadFile(pathname + wxT("/view.png"), wxBITMAP_TYPE_PNG))
			enabled_bmp = wxBitmap(view_xpm);
//		std::cout << "view w="<< enabled_bmp.GetWidth() << " h="<<enabled_bmp.GetHeight()<<std::endl;
//		enabled_bmp.SetWidth(16);
//		enabled_bmp.SetHeight(15);
		toolbar->AddRadioTool(MMP_TOOL_ARROW, _("View"), enabled_bmp,
			wxNullBitmap);

//		std::cout << "lasso w="<< enabled_bmp.GetWidth() << " h="<<enabled_bmp.GetHeight()<<std::endl;
		enabled_bmp = wxBitmap(rect_lasso_xpm);
//		enabled_bmp.SetWidth(16);
//		enabled_bmp.SetHeight(15);
		toolbar->AddRadioTool(MMP_TOOL_LASSO, _("Select"), enabled_bmp,
			wxNullBitmap);

		enabled_bmp = wxBitmap(hand_xpm);
//		enabled_bmp.LoadFile(pathname + wxT("/test.jpg"), wxBITMAP_TYPE_JPEG);
//		std::cout << "hand w="<< enabled_bmp.GetWidth() << " h="<<enabled_bmp.GetHeight()<<std::endl;
//		enabled_bmp.SetWidth(16);
//		enabled_bmp.SetHeight(15);
		
		toolbar->AddRadioTool(MMP_TOOL_HAND, _("Edit"), enabled_bmp,
			wxNullBitmap);

		toolbar->AddSeparator();
		toolbar->Realize();

	} else {
		delete toolbar;
		toolbar = NULL;

		SetToolBar(NULL);
	}

	glCanvas->SizeChanged();
}

void MolDisplayWin::menuBuilderShowBuildTools(wxCommandEvent &/*event*/) {
	ToggleBuilderPalette();
}

void MolDisplayWin::OnSaveStructureUpdate(wxUpdateUIEvent& event) {

	// Only require some atoms to be selected in order to save a 
	// prototype. A single atom as a prototype doesn't make sense.
	event.Enable(MainData->GetCurrentFramePtr()->GetNumAtomsSelected() > 1);

}

void MolDisplayWin::menuBuilderSaveStructure(wxCommandEvent &/*event*/) {

	StopAnimations();
	Frame *frame = MainData->GetCurrentFramePtr();
	mpAtom *atoms = frame->GetAtomData();
	Bond *bonds = frame->GetBondData();
	Structure *struc;
	int si = 0;
	int ai, bi;
	int *new_ids;
	long natoms_selected = frame->GetNumAtomsSelected();
	bool has_abinitio = false, has_efrag = false;
	long fragId = -1;

	// Don't bother adding a prototype if nothing's selected.
	if (!natoms_selected) {
		return;
	}

	// We make space for the new structure here.  The memory will be owned
	// by the build palette.
	struc = new Structure;
	struc->atoms.resize(natoms_selected);

	// The IDs of the selected atoms will be collapsed so that they're
	// consecutive within the structure.  But to export bonds to the structure,
	// we need a mapping from the current ID to the new ID.
	new_ids = new int[frame->GetNumAtoms()];

	si = 0;
	for (ai = 0; ai < frame->GetNumAtoms(); ai++) {
		if (frame->GetAtomSelection(ai)) {
			struc->atoms[si] = atoms[ai];
			new_ids[ai] = si;
			si++;

			// A prototype can be any number of all electron atoms or one
			// effective fragment.
			if (atoms[ai].IsEffectiveFragment()) {
				has_efrag = true;
				if (fragId < 0) {
					fragId = atoms[ai].GetFragmentNumber();
					struc->FragName = MainData->GetFragmentName(fragId-1);
				} else if (fragId != atoms[ai].GetFragmentNumber()) {
					MessageAlert("A prototype can consist of only a single effective fragment.");
					delete struc;
					delete[] new_ids;
					return;
				}
			} else {
				has_abinitio = true;
			}

		} else {
			new_ids[ai] = -1;
		}
	}

	if (has_abinitio && has_efrag) {
		MessageAlert("Prototypes can not mix all-electron and effective fragment atoms.");
		delete struc;
		delete[] new_ids;
		return;
	}

	// If this prototype is an effective fragment with a special definition,
	// we have to save out its raw text.
	if (struc->FragName.size()) {
		const EFrag * frag = MainData->GetEffectiveFragmentDefinition(struc->FragName);
		if (frag) {
			struc->frag_def = std::string(frag->GetText());
		}
	}

	Bond new_bond;
	std::vector<Bond> new_bonds;
	for (bi = 0; bi < frame->GetNumBonds(); bi++) {
		if (frame->GetAtomSelection(bonds[bi].Atom1) &&
		    frame->GetAtomSelection(bonds[bi].Atom2)) {
			new_bond = Bond(bonds[bi]);
			new_bond.Atom1 = new_ids[new_bond.Atom1];
			new_bond.Atom2 = new_ids[new_bond.Atom2];
			new_bonds.push_back(new_bond);
		}
	}

	struc->bonds = std::move(new_bonds);
	delete[] new_ids;

	wxTextEntryDialog *dlg =
	   new wxTextEntryDialog(this,
				_("Please enter a name for this custom prototype:"),
				_("Add Prototype"));
	int result;
	do {
		result = dlg->ShowModal();
	} while (result != wxID_CANCEL && dlg->GetValue().Len() <= 0);

	struc->name = dlg->GetValue();

	if (result == wxID_OK) {
		BuilderTool->AddUserStructure(struc);
	} else {
		delete struc;
	}

}

void MolDisplayWin::OnShowNormalScreen(wxUpdateUIEvent& event) {
	event.Check(show_fullscreen);
}

void MolDisplayWin::menuViewShowFullScreen(wxCommandEvent &/*event*/) {
	show_fullscreen = !show_fullscreen;
	ShowFullScreen(show_fullscreen,
				   wxFULLSCREEN_NOCAPTION | wxFULLSCREEN_NOBORDER);
}

void MolDisplayWin::menuViewShowNormalMode(wxCommandEvent &/*event*/) {
	MainData->SetDrawMode(1-MainData->GetDrawMode());
	ResetModel(false);
	Dirtify();
}

void MolDisplayWin::menuViewPrevNormalMode(wxCommandEvent &/*event*/) {
	if (MainData->GetCurrentFramePtr()->GetFrequencies()) {
		if (MainData->GetCurrentFramePtr()->GetFrequencies()->CurrentMode>0) {
			ChangeModes(MainData->GetCurrentFramePtr()->GetFrequencies()->CurrentMode - 1);
		}
	}
}
void MolDisplayWin::menuViewNextNormalMode(wxCommandEvent &/*event*/) {
	if (MainData->GetCurrentFramePtr()->GetFrequencies()) {
		if (MainData->GetCurrentFramePtr()->GetFrequencies()->CurrentMode<(MainData->GetCurrentFramePtr()->GetFrequencies()->NumModes-1)) {
			ChangeModes(MainData->GetCurrentFramePtr()->GetFrequencies()->CurrentMode + 1);
		}
	}
}
void MolDisplayWin::menuViewOffsetAlongMode(wxCommandEvent &/*event*/) {
	StopAnimations();
	CoordinateOffset * co = new CoordinateOffset(this);
	co->ShowModal();
	co->Destroy();
}
void MolDisplayWin::OnViewGradientUpdate(wxUpdateUIEvent& event) {
	event.Enable(false);
	event.Check(false);
	event.SetText(_T("Show Energy Gradient\tCtrl+G"));
	if (MainData->GradientVectorAvailable()) {
		event.Enable(true);
		event.Check(Prefs->DisplayGradient());
		if (Prefs->InvertGradient()) event.SetText(_T("Show Force\tCtrl+G"));
	}
}
void MolDisplayWin::menuViewShowGradient(wxCommandEvent &/*event*/) {
	Prefs->DisplayGradient(1-Prefs->DisplayGradient());
	ResetModel(false);
	Dirtify();
}

void MolDisplayWin::menuViewCenter(wxCommandEvent &/*event*/) {
	MainData->CenterModelWindow();
	ResetModel(false);
	Dirtify();
}
void MolDisplayWin::menuViewToggleAutoRotation(wxCommandEvent &/*event*/) {
	if (rotate_timer.IsRunning()) {
		rotate_timer.Stop();
		Prefs->SetAutoRotating(false);
	} else {
		int z;
		Prefs->GetAutoRotationVector(inertia.x, inertia.y, z);
		rotate_timer.Start(33, false);
		Prefs->SetAutoRotating(true);
	}
}
void MolDisplayWin::OnModeAnimation(wxTimerEvent & /*event*/) {
	if (ModeAnimationData) {
		if (ModeAnimationData->iPoint == ModeAnimationData->NumPoints ||
		    ModeAnimationData->iPoint == -ModeAnimationData->NumPoints) {
			ModeAnimationData->inc *= -1;
			ModeAnimationData->offsetFactor *= -1.0;
		}
		ModeAnimationData->iPoint += ModeAnimationData->inc;
		Frame * lFrame = MainData->GetCurrentFramePtr();
		mpAtom * lAtoms = lFrame->GetAtomData();
		for (int iatm=0; iatm<(lFrame->GetNumAtoms()); iatm++) {
			lAtoms[iatm].Position.x += ModeAnimationData->offsetFactor*(ModeAnimationData->ModeOffset[iatm].x);
			lAtoms[iatm].Position.y += ModeAnimationData->offsetFactor*(ModeAnimationData->ModeOffset[iatm].y);
			lAtoms[iatm].Position.z += ModeAnimationData->offsetFactor*(ModeAnimationData->ModeOffset[iatm].z);
		}
		ResetModel(false);
	}
}
void MolDisplayWin::menuViewAnimateMode(wxCommandEvent &/*event*/) {
	if (ModeAnimationData) { //if data already exists toggle off the animation
		ModeAnimationData->m_timer.Stop();
		MainData->SetDrawMode(ModeAnimationData->SavedDrawMode);
		for (int iatm=0; iatm<(MainData->GetCurrentFramePtr()->GetNumAtoms()); iatm++) {
			MainData->GetCurrentFramePtr()->GetAtom(iatm).Position = ModeAnimationData->SavedCoordinates[iatm];
		}
		delete ModeAnimationData;
		ModeAnimationData = NULL;
		ResetModel(false);
	} else {
		if (!MainData->GetCurrentFramePtr()->GetFrequencies()) return;
		Frame * lFrame = MainData->GetCurrentFramePtr();
		const VibRec * vibs = lFrame->GetFrequencies();
		const CPoint3D * modeVectors =
			vibs->GetModeVectors(vibs->GetCurrentMode(), lFrame->GetNumAtoms());
		if (!modeVectors) return;
		ModeAnimationData = new ModeAnimation();
		ModeAnimationData->SavedDrawMode = false;
		ModeAnimationData->iPoint = 1;
		ModeAnimationData->inc = 1;
		ModeAnimationData->SavedCoordinates.reserve(lFrame->GetNumAtoms());
		ModeAnimationData->ModeOffset.reserve(lFrame->GetNumAtoms());
		
		if (MainData->GetDrawMode()) {
			ModeAnimationData->SavedDrawMode = true;
			if (!Prefs->GetAnimateMode()) MainData->SetDrawMode(false);
		}
		//The offset factor may need some work yet...
		ModeAnimationData->NumPoints = Prefs->GetAnimationSpeed();
		ModeAnimationData->offsetFactor = 1.0/(4.5*Prefs->GetAnimationSpeed());
		float   VectorScale = Prefs->GetVectorScale();
		mpAtom * lAtoms = lFrame->GetAtomData();
		CPoint3D temp;
		for (int iatm=0; iatm<(lFrame->GetNumAtoms()); iatm++) {
			ModeAnimationData->SavedCoordinates.push_back(lAtoms[iatm].Position);
			temp = modeVectors[iatm];
			temp *= VectorScale;
			ModeAnimationData->ModeOffset.push_back(temp);
		}
		ModeAnimationData->m_timer.SetOwner(this, MMP_ANIMATEMODETIMER);
		ModeAnimationData->m_timer.Start(30);//Go for about 30 frames per second
	}
}
void MolDisplayWin::menuViewShowAxis(wxCommandEvent &/*event*/) {
	MainData->SetShowAxis(1-MainData->ShowAxis());
	UpdateModelDisplay();
	Dirtify();
}
void MolDisplayWin::menuViewShowSymmetryOperators(wxCommandEvent &/*event*/) {
	Prefs->ShowSymmetryOperators(1-Prefs->ShowSymmetryOperators());
	UpdateModelDisplay();
	Dirtify();
}

void MolDisplayWin::menuViewHideAtomLabels(wxCommandEvent &/*event*/)
{
	Prefs->ShowAtomicSymbolLabels(false);
	Prefs->ShowAtomNumberLabels(false);
	UpdateModelDisplay();
	Dirtify();
}

void MolDisplayWin::menuViewShowAtomLabel(wxCommandEvent &/*event*/)
{
	Prefs->ShowAtomicSymbolLabels(true);
	Prefs->ShowAtomNumberLabels(false);
	UpdateModelDisplay();
	Dirtify();
}

void MolDisplayWin::menuViewShowAtomNumber(wxCommandEvent &/*event*/)
{
	Prefs->ShowAtomicSymbolLabels(false);
	Prefs->ShowAtomNumberLabels(true);
	UpdateModelDisplay();
	Dirtify();
}
void MolDisplayWin::menuViewShowBothAtomLabels(wxCommandEvent &/*event*/)
{
	Prefs->ShowAtomicSymbolLabels(true);
	Prefs->ShowAtomNumberLabels(true);
	UpdateModelDisplay();
	Dirtify();
}
void MolDisplayWin::menuViewAddMarkAnnotation(wxCommandEvent &/*event*/) {
	for (int i=0; i<MainData->GetCurrentFramePtr()->GetNumAtoms(); i++) {
		if (MainData->GetCurrentFramePtr()->GetAtomSelection(i)) {
			MainData->AddAnnotation(std::make_unique<AnnotationMarker>(i));
		}
	}
	UpdateModelDisplay();
	Dirtify();
}
void MolDisplayWin::menuViewAddAnnotation(wxCommandEvent &event) {
	wxCommandEvent foo;
	foo.SetId(event.GetId()-MMP_ADDMARKANNOTATION+GL_Popup_Mark_Atom);
	glCanvas->AddAnnotation(foo);
}
void MolDisplayWin::menuViewDeleteAllAnnotations(wxCommandEvent &/*event*/) {
	MainData->DeleteAllAnnotations();
	UpdateModelDisplay();
	Dirtify();
}

void MolDisplayWin::menuViewShow2DPattern(wxCommandEvent &/*event*/) {
	Prefs->Show2DPattern(1-Prefs->Show2DPattern());
	UpdateModelDisplay();
	Dirtify();
}

void MolDisplayWin::menuViewWireFrameStyle(wxCommandEvent &/*event*/)
{
	Prefs->DrawBallnStick(false);
	Prefs->DrawWireFrame(true);
	UpdateModelDisplay();
	Dirtify();
}
void MolDisplayWin::menuViewBallAndStickStyle(wxCommandEvent &/*event*/)
{
	Prefs->DrawBallnStick(true);
	Prefs->DrawWireFrame(false);
	UpdateModelDisplay();
	Dirtify();
}

void MolDisplayWin::menuViewEFP_Wireframe(wxCommandEvent &/*event*/)
{
	Prefs->ShowEFPWireFrame(1-Prefs->ShowEFPWireFrame());
	UpdateModelDisplay();
	Dirtify();
}

void MolDisplayWin::menuViewToggleAIAtomsVis(wxCommandEvent &/*event*/) {
	MainData->GetCurrentFramePtr()->toggleAbInitioVisibility();
	ResetModel(false);
	Dirtify();
}

void MolDisplayWin::menuViewToggleMMAtomsVis(wxCommandEvent &/*event*/) {
	MainData->GetCurrentFramePtr()->toggleMMAtomVisibility();
	ResetModel(false);
	Dirtify();
}

void MolDisplayWin::menuViewToggleEFPAtomsVis(wxCommandEvent &/*event*/) {
	MainData->GetCurrentFramePtr()->toggleEFPVisibility();
	ResetModel(false);
	Dirtify();
}

void MolDisplayWin::menuViewAnimateFrames(wxCommandEvent &/*event*/) {
	int AnimateTime = 10*Prefs->GetAnimateTime();
	if (AnimateTime < 1) AnimateTime = 1;
	if (m_timer.IsRunning()) {
		m_timer.Stop();
		timerRunning = false;
	} else {
		if (MainData->GetCurrentFrame() >= MainData->GetNumFrames())
			ChangeFrames(1);
		else
			ChangeFrames(MainData->GetCurrentFrame()+1);
		m_timer.SetOwner(this, MMP_ANIMATEFRAMESTIMER);
		m_timer.Start(AnimateTime, wxTIMER_CONTINUOUS);
		timerRunning = true;
	}
}

void MolDisplayWin::menuViewShrink_10(wxCommandEvent &/*event*/) {
	MainData->SetMoleculeSize(Camera::ZoomByFactor(MainData->GetMoleculeSize(), 1.1f));
	ResetView();
	Dirtify();
}

void MolDisplayWin::menuViewEnlarge_10(wxCommandEvent &/*event*/) {
	MainData->SetMoleculeSize(Camera::ZoomByFactor(MainData->GetMoleculeSize(), 0.9f));
	ResetView();
	Dirtify();
}

void MolDisplayWin::menuViewSetWindowParameters(wxCommandEvent &/*event*/) {
	windowparameters * temp = new windowparameters(this);
	if (temp->ShowModal() != wxID_CANCEL) {
		Dirtify();
	}
	temp->Destroy();
}

void MolDisplayWin::menuViewRotateInPlace(const Matrix4D new_m) {

	Matrix4D ri;
	CPoint3D trans_centroid, rot_centroid, rot2_centroid;

	Matrix4D rotation;
	MainData->GetRotationMatrix(rotation);
	trans_centroid = MainData->GetMolCentroid() - MainData->GetCentroid();
	Rotate3DPt(rotation, trans_centroid, &rot_centroid);

	MainData->SetRotationMatrix(new_m);

	InverseMatrix(new_m, ri);
	Rotate3DPt(ri, rot_centroid, &rot2_centroid);
	CPoint3D new_centroid = rot2_centroid - MainData->GetMolCentroid();
	new_centroid *= -1.0;
	MainData->SetModelCenter(&new_centroid);
	MainData->ResetRotation();
	ResetView();
	Dirtify();
}

void MolDisplayWin::menuViewRotateTo_X_axis(wxCommandEvent &/*event*/) {

	Matrix4D new_m;
	InitRotationMatrix(new_m);
	new_m[0][2] = new_m[1][1] = 1.0;
	new_m[2][0] = -1.0;
	new_m[0][0] = new_m[2][2] = new_m[1][0] = new_m[0][1] =
	   new_m[1][2] = new_m[2][1] = 0.0;

	menuViewRotateInPlace(new_m);
}

void MolDisplayWin::menuViewRotateTo_Y_axis(wxCommandEvent &/*event*/) {

	Matrix4D new_m;
	InitRotationMatrix(new_m);
	new_m[0][0] = new_m[1][2] = 1.0;
	new_m[2][1] = -1.0;
	new_m[1][1] = new_m[2][2] = new_m[0][1] = new_m[0][2] =
	   new_m[1][0] = new_m[2][0] = 0.0;

	menuViewRotateInPlace(new_m);
}

void MolDisplayWin::menuViewRotateTo_Z_axis(wxCommandEvent &/*event*/) {

	Matrix4D new_m;
	InitRotationMatrix(new_m);

	menuViewRotateInPlace(new_m);
}

void MolDisplayWin::menuViewRotate180_horizontal(wxCommandEvent &/*event*/) {

	Matrix4D tmp;
	Matrix4D new_m;
	MainData->GetRotationMatrix(tmp);
	MainData->FlipRotation(0);
	MainData->GetRotationMatrix(new_m);
	MainData->SetRotationMatrix(tmp);
	menuViewRotateInPlace(new_m);
}

void MolDisplayWin::menuViewRotate180_vertical(wxCommandEvent &/*event*/) {

	Matrix4D tmp;
	Matrix4D new_m;
	MainData->GetRotationMatrix(tmp);
	MainData->FlipRotation(1);
	MainData->GetRotationMatrix(new_m);
	MainData->SetRotationMatrix(tmp);
	menuViewRotateInPlace(new_m);
}

void MolDisplayWin::menuViewRotatePrinciple_orientation(wxCommandEvent &/*event*/) {
	StopAnimations();
	MainData->RotateToPrincipleOrientation(Prefs);
	ResetView();
	Dirtify();
}

void MolDisplayWin::menuViewRotateOther(wxCommandEvent &/*event*/) {
	StopAnimations();
	{
		CPoint3D center = MainData->GetMolCentroid();
		MainData->SetModelCenter(&center);
	}
	SetScreenPlane * temp = new SetScreenPlane(this);
	temp->Show();
}

void MolDisplayWin::menuMoleculeSetBondLength(wxCommandEvent &/*event*/) {
	StopAnimations();
	//The set bond length dialog does the work
	SetBondLength * dlg = new SetBondLength(this);
	dlg->ShowModal();
	dlg->Destroy();
	Dirtify();
}

void MolDisplayWin::menuPreferences(wxCommandEvent &event) 
{
		bool isGlobal = true;
		int id = event.GetId();

	if ( id == wxID_PREFERENCES )
		isGlobal = true;
	else if ( id == MMP_LOCAL_PREFERENCES )
		isGlobal = false;
	else
		MessageAlert("This shouldn't happen!");

	if (prefsDlg) {
		prefsDlg->Raise();
	} else {
		prefsDlg = new setPreference(this, isGlobal);
		if (!isGlobal) {
			winData.PrefsWindowVisible(true);
			prefsDlg->SetSize(ToWx(winData.GetPrefsWinRect()));
		}
		prefsDlg->Show();
	}
}
void MolDisplayWin::ClosePrefsWindow(void) {
	if (prefsDlg) {
		winData.SetPrefsWinRect(FromWx(prefsDlg->GetRect()));
		prefsDlg->Destroy();
		prefsDlg = NULL;
		winData.PrefsWindowVisible(false);
	}
}

void MolDisplayWin::menuMoleculeSetFrameEnergy(wxCommandEvent &/*event*/) {
	StopAnimations();
	FrameEnergy * dlg = new FrameEnergy(this);
	dlg->ShowModal();
	dlg->Destroy();
	UpdateFrameText();
	if(energyPlotWindow != NULL) {
		energyPlotWindow->RegenData();
	}
	Dirtify();
}

void MolDisplayWin::menuMoleculeCreateLLMPath(wxCommandEvent &/*event*/) {
	StopAnimations();
	//The create LLM dialog does the work
	LLMDialog * llm = new LLMDialog(this);
	llm->ShowModal();
	llm->Destroy();
	Dirtify();
}
void MolDisplayWin::menuMoleculeMinimizeFrameMovements(wxCommandEvent &/*event*/) {
	StopAnimations();
	BeginOperation();
	MainData->LinearLeastSquaresFit(ProgressInd.get());
	FinishOperation();
	Dirtify();
}
void MolDisplayWin::menuSetPointGroup(wxCommandEvent &event) {
	GAMESSPointGroup pg =
		(GAMESSPointGroup)(event.GetId() - MMP_PGC1 + EnumValue(GAMESSPointGroup::GAMESS_C1));
	MainData->GetInputData();	//creates the input options when they do not exist
	MainData->GetInputData()->Data->SetPointGroup(pg);
	ResetView();
	Dirtify();
}
void MolDisplayWin::menuSetPointGroupOrder(wxCommandEvent &event) {
	int order = event.GetId() - MMP_PGORDER2 + 2;
	MainData->GetInputData();	//creates the input options when they do not exist
	MainData->GetInputData()->Data->SetPointGroupOrder(order);
	ResetView();
	Dirtify();
}
void MolDisplayWin::menuMoleculeDetermineSym(wxCommandEvent &/*event*/) {
	StopAnimations();
	SymmetryPointGroupDlg * dlg = new SymmetryPointGroupDlg(this);
	if (dlg->ShowModal() != wxID_CANCEL) {
		//retrieve the selection and set the point group
		GAMESSPointGroup temp;
		int order;
		if (dlg->GetSelectedPointGroup(temp, order)) {
			CreateFrameSnapShot();
			MainData->GetInputData();	//creates the input options when they do not exist
			MainData->GetInputData()->Data->SetPointGroup(temp);
			MainData->GetInputData()->Data->SetPointGroupOrder(order);
			MainData->RotateToPrincipleOrientation(Prefs, dlg->GetTolerance());
			MainData->StickCoordinates();
			//update the list of symmetry unique atoms
			MainData->GenerateSymmetryUniqueAtoms(dlg->GetTolerance());
			MainData->SymmetrizeCoordinates();
			MainData->StickCoordinates();
			if (coordsWindow) coordsWindow->FrameChanged();
			ResetView();
			Dirtify();
		}
	}
	dlg->Destroy();
}
void MolDisplayWin::menuMoleculeSymCoords(wxCommandEvent &/*event*/) {
	StopAnimations();
	MainData->RotateToPrincipleOrientation(Prefs);
	MainData->StickCoordinates();
	if (coordsWindow) coordsWindow->FrameChanged();
	ResetView();
	Dirtify();
}
void MolDisplayWin::menuMoleculeConvertToBohr(wxCommandEvent &/*event*/) {
	StopAnimations();
	CreateFrameSnapShot();
	MainData->UnitConversion(0);
	ResetAllWindows();
	Dirtify();
}
void MolDisplayWin::menuMoleculeConvertToAngstroms(wxCommandEvent &/*event*/) {
	StopAnimations();
	CreateFrameSnapShot();
	MainData->UnitConversion(1);
	ResetAllWindows();
	Dirtify();
}
void MolDisplayWin::menuMoleculeInvertNormalMode(wxCommandEvent &/*event*/) {
	StopAnimations();
	MainData->InvertMode();
	ResetModel(false);
	Dirtify();
}

void MolDisplayWin::menuBuilderAddHydrogens(wxCommandEvent &/*event*/) {
	bool snapshotCreated=false;
	Frame *	lFrame=MainData->GetCurrentFramePtr();
	long NumAtoms = lFrame->GetNumAtoms();
	
	for (int iatom=0; iatom<NumAtoms; iatom++) {
		short coordination = lFrame->GetAtom(iatom).GetCoordinationNumber();
		int bondCount = 0;
		for (long i=0; i<lFrame->GetNumBonds(); i++) {
			if ((iatom == lFrame->GetBond(i).Atom1 || iatom == lFrame->GetBond(i).Atom2) &&
				lFrame->GetBond(i).Order > BondOrder::kHydrogenBond) {
				bondCount++;
			}
		}
		for (int k=bondCount; k<coordination; k++) {
			if (!snapshotCreated) {
				CreateFrameSnapShot();
				snapshotCreated = true;
			}
			CPoint3D origin;
			const CPoint3D vector = SceneBuilder::BondSiteDirection(
				*lFrame, iatom, k).value_or(CPoint3D());
			lFrame->GetAtomPosition(iatom, origin);
			MainData->NewAtom(1, origin + vector * 0.01 *
			                  (Prefs->GetAtomSize(lFrame->GetAtomType(iatom)-1) + Prefs->GetAtomSize(0)));
			lFrame->GetAtom(lFrame->GetNumAtoms()-1).SetCoordinationNumber(1);
			lFrame->AddBond(iatom, lFrame->GetNumAtoms() - 1, BondOrder::kSingleBond);
		}
	}
	if (snapshotCreated) {
		ResetModel(false);
		AtomsChanged(true, false);
		Dirtify();
	}
}
void MolDisplayWin::menuBuilderDeleteHydrogens(wxCommandEvent &/*event*/) {
	//Strip off hydrogen atoms from the system. Leave non-bonded hydrogens alone and leave
	//hydrogens that are part of fragments alone. I am tempted to leave hydrogens that are
	//added as part of a precomputed fragment as well. I don't have the infrastructure for that
	//in place yet though.
	bool snapshotCreated=false;
	Frame *	lFrame=MainData->GetCurrentFramePtr();
	
	for (int iatom=0; iatom<lFrame->GetNumAtoms(); iatom++) {
		if (lFrame->GetAtom(iatom).Type == 1 ) {
			if (lFrame->GetAtom(iatom).IsEffectiveFragment() || lFrame->GetAtom(iatom).IsSIMOMMAtom()) continue;
			bool hasBonds=false;
			for (long i=0; i<lFrame->GetNumBonds(); i++) {
				if ((iatom == lFrame->GetBond(i).Atom1 || iatom == lFrame->GetBond(i).Atom2) &&
					lFrame->GetBond(i).Order > BondOrder::kHydrogenBond) {
					hasBonds = true;
					break;
				}
			}
			if (hasBonds) {
				if (!snapshotCreated) {
					CreateFrameSnapShot();
					snapshotCreated = true;
				}
				MainData->DeleteAtom(iatom, false);
				iatom --;
			}
		}
	}
	if (snapshotCreated) {
		ResetModel(false);
		AtomsChanged(true, false);
		Dirtify();
	}
}

void MolDisplayWin::menuBuilderCleanUpGeometry(wxCommandEvent & /*event*/) {
	// A frame animation would show another frame while the progress dialog is open
	StopAnimations();
	Frame * lFrame = MainData->GetCurrentFramePtr();
	std::optional<mmp::Minimization> result;
	BeginOperation();
	ProgressInd->ChangeText("Cleaning up the geometry...");
	try {
		mmp::MinimizerOptions options;
		options.proceed = [this, &options](int step, double) {
			return ProgressInd->UpdateProgress(100.0f * static_cast<float>(step) /
											   static_cast<float>(options.maxSteps));
		};
		result = mmp::CleanUpGeometry(*lFrame, options);
	} catch (const mmp::Error & error) {
		FinishOperation();
		MessageAlert(error.what());
		return;
	}
	FinishOperation();
	// Nothing to undo when the user cancelled or the structure was clean already
	if (result->outcome == mmp::MinimizerOutcome::Cancelled ||
		!(result->energy < result->startEnergy))
		return;

	CreateFrameSnapShot();
	mmp::SetCoordinates(*lFrame, result->coordinates);
	ResetModel(false);
	AtomsChanged(true, false);
	if (result->outcome != mmp::MinimizerOutcome::Converged)
		MessageAlert("The geometry is better but not fully relaxed. Choose Clean Up Geometry again "
					 "to go on.");
}

void MolDisplayWin::menuBuilderShowBondSites(wxCommandEvent &/*event*/) {
	show_bond_sites = !show_bond_sites;
	UpdateModelDisplay();
}

void MolDisplayWin::menuBuilderSymmetryEdit(wxCommandEvent &/*event*/) {
	edit_symmetrically = !edit_symmetrically;

	// When we start editing symmetrically, we deselect symmetry dependent 
	// atoms so they don't bundled together with operations that blindly
	// edit all selected atoms.
	if (edit_symmetrically) {
		Frame *lFrame = MainData->GetCurrentFramePtr();
		for (int i = 0; i < lFrame->GetNumAtoms(); i++) {
			if (!lFrame->GetAtom(i).IsSymmetryUnique()) {
				lFrame->SetAtomSelection(i, false);
			}
		}
	}

	UpdateModelDisplay();
}


void MolDisplayWin::KeyHandler(wxKeyEvent & event) {
	int key = event.GetKeyCode();
	if (!event.HasModifiers()) {
		switch (key) {
			case 'b': case 'B':
				// This used to call glEdgeFlag(GL_TRUE), which sets the
				// default and which nothing reads.
				break;
			case '[':
				if (MainData->GetCurrentFramePtr()->GetFrequencies() &&
				    MainData->GetCurrentFramePtr()->GetFrequencies()->CurrentMode > 0) {
					ChangeModes(MainData->GetCurrentFramePtr()->GetFrequencies()->CurrentMode - 1);
				}
				break;
			case ']':
				if (MainData->GetCurrentFramePtr()->GetFrequencies() &&
				    MainData->GetCurrentFramePtr()->GetFrequencies()->CurrentMode < MainData->GetCurrentFramePtr()->GetFrequencies()->NumModes - 1) {
					ChangeModes(MainData->GetCurrentFramePtr()->GetFrequencies()->CurrentMode + 1);
				}
				break;
			case WXK_BACK:
			case WXK_DELETE:
				DeleteSelected();
				glCanvas->Draw();
				return;
				break;
			case WXK_LEFT:
				if (MainData->GetCurrentFrame()>1) {
					ChangeFrames(MainData->GetCurrentFrame() - 1);
				}
				break;
			case WXK_RIGHT:
				if (MainData->GetCurrentFrame()<MainData->GetNumFrames()) {
					ChangeFrames(MainData->GetCurrentFrame() + 1);
				}
				break;
			case WXK_HOME:
				if (MainData->GetCurrentFrame()>1) {
					ChangeFrames(1);
				}
				break;
			case WXK_END:
				if (MainData->GetCurrentFrame()<MainData->GetNumFrames()) {
					ChangeFrames(MainData->GetNumFrames());
				}
				break;
			case WXK_ESCAPE:
				if (show_fullscreen) {
					show_fullscreen = false;
					ShowFullScreen(false);
				}
				break;
			default:
				if (InEditMode() &&
				    ((key >= 'a' && key <= 'z') || (key >= 'A' && key <= 'Z'))) {
					//Pass general chars to the periodic table to set the atom type
					// TODO: A temporary hack to register outside event.
					event.m_x = -50;
					event.m_y = -50;
					BuilderTool->KeyHandler(event);
					/* return; //I don't think there is any reason to skip on this case? */
				}
				break;
		}
	} else if (key == WXK_ALT && InEditMode()) {
		toolbar->ToggleTool(MMP_TOOL_LASSO, true);
		glCanvas->SetCursor(wxCursor(*wxCROSS_CURSOR));
		UpdateModelDisplay();
		
		mAltModifyingToolBar = true;
	} else if (event.AltDown()) {
		switch (key) {	//as long as we are called from a keydown handler these will upper case
			case 'A':   //option - a
				MainData->GetCurrentFramePtr()->toggleAbInitioVisibility();
				ResetModel(false);
				Dirtify();
				break;
			case 'E':   //option - e
				MainData->GetCurrentFramePtr()->toggleEFPVisibility();
				ResetModel(false);
				Dirtify();
				break;
			case 'S':   //option - s
				MainData->GetCurrentFramePtr()->toggleMMAtomVisibility();
				ResetModel(false);
				Dirtify();
				break;
		}
	}
	event.Skip();
}

/**
 * Deletes the selected atoms if currently in edit mode.
 */
void MolDisplayWin::DeleteSelected() {

	if (InEditMode()) {
		if (mHighliteState) {
			CreateFrameSnapShot();

			// Delete each atom that's selected.
			for (long i=MainData->GetCurrentFramePtr()->GetNumAtoms()-1; i>=0; i--) {
				if (MainData->GetCurrentFramePtr()->GetAtom(i).GetSelectState()) {
					long j = MainData->DeleteAtom(i, false);
						//restart the scan if more than 1 atom is removed.
					if ((j==0)&&(i!=0)) i = MainData->GetCurrentFramePtr()->GetNumAtoms()-1;
				}
			}

			// Nothing's highlighted anymore, so turn some features off.
			mHighliteState = false;
			AtomsChanged(true, true);
			/* AdjustMenus(); */
			menuEdit->UpdateUI();
		}
	}

}

void MolDisplayWin::KeyUpHandler(wxKeyEvent & event) {
	//the only keyup event we care about at the moment is alt up when in edit/select mode
	int key = event.GetKeyCode();
	if (key == WXK_ALT && Prefs->ToolbarShown()) {
		if (mAltModifyingToolBar) {
			toolbar->ToggleTool(MMP_TOOL_HAND, true);
			glCanvas->SetCursor(wxCursor(wxCURSOR_HAND));
			UpdateModelDisplay();
			
			mAltModifyingToolBar = false;
		}
	}
	event.Skip();
}
void MolDisplayWin::menuWindowBonds(wxCommandEvent &/*event*/) {
	if (bondsWindow) { //need to bring it to the front...
		bondsWindow->Raise();
	} else {
		StopAnimations();	//Need to stop animations or a mode animation will cause the bond lengths to be incorrect
		bondsWindow = new BondsDlg(this);
		bondsWindow->SetSize(ToWx(winData.GetBondsWinRect()));
		bondsWindow->Show();
	}
	winData.BondsWindowVisible(true);
}
void MolDisplayWin::menuWindowMoleculeDisplay(wxCommandEvent &/*event*/) {
	// This function is called by a menu item under a subwindow.
	// Since this window always exists we just need to bring it to the front.
	Raise();
}
void MolDisplayWin::CloseBondsWindow(void) {
	if (bondsWindow) {
		winData.SetBondsWinRect(FromWx(bondsWindow->GetRect()));
		bondsWindow->Destroy();
		bondsWindow = NULL;
	}
	winData.BondsWindowVisible(false);
}
void MolDisplayWin::menuWindowCoordinates(wxCommandEvent &/*event*/) {
	if (coordsWindow) { //need to bring it to the front...
		coordsWindow->Raise();
	} else {
		coordsWindow = new CoordinatesWindow(this);
		coordsWindow->SetSize(ToWx(winData.GetCoordsWinRect()));
		coordsWindow->Show();
	}
	winData.CoordsWindowVisible(true);
}
void MolDisplayWin::CloseCoordsWindow(void) {
	if (coordsWindow) {
		winData.SetCoordsWinRect(FromWx(coordsWindow->GetRect()));
		coordsWindow->Destroy();
		coordsWindow = NULL;
	}
	winData.CoordsWindowVisible(false);
}
void MolDisplayWin::menuWindowEnergy_plot(wxCommandEvent &/*event*/) {
	if(energyPlotWindow) { // need to bring it to the front...
		energyPlotWindow->Raise();
	}
	else {
		energyPlotWindow = new EnergyPlotDialog(this);
		energyPlotWindow->SetSize(ToWx(winData.GetEnergyWinRect()));
		energyPlotWindow->Show();
	}
	winData.EnergyWindowVisible(true);
}
void MolDisplayWin::CloseEnergy_plotWindow(void) {
	if(energyPlotWindow) {
		winData.SetEnergyWinRect(FromWx(energyPlotWindow->GetRect()));
		energyPlotWindow->Destroy();
		energyPlotWindow = NULL;
	}
	winData.EnergyWindowVisible(false);
}
void MolDisplayWin::menuWindowFrequencies(wxCommandEvent &/*event*/) {
	if(frequenciesWindow) { // need to bring it to the front...
		frequenciesWindow->Raise();
	}
	else {
		frequenciesWindow = new FrequenciesDialog(this);
		frequenciesWindow->SetSize(ToWx(winData.GetFrequencyWinRect()));
		frequenciesWindow->Show();
	}
	winData.FreqWindowVisible(true);
}
void MolDisplayWin::CloseFrequenciesWindow(void) {
	if(frequenciesWindow) {
		winData.SetFrequencyWinRect(FromWx(frequenciesWindow->GetRect()));
		frequenciesWindow->Destroy();
		frequenciesWindow = NULL;
	}
	winData.FreqWindowVisible(false);
}

void MolDisplayWin::menuWindowInput_builder(wxCommandEvent &/*event*/) {
	StopAnimations(); // the input takes the geometry at rest
	if(inputBuilderWindow) {
		inputBuilderWindow->Raise();
	}
	else {
		inputBuilderWindow = new InputBuilderFrame(this);
		inputBuilderWindow->Show();
	}
	winData.InputBWindowVisible(true);
}

void MolDisplayWin::CloseInputBuilderWindow(void) {
	if(inputBuilderWindow) {
		winData.SetInputBWinRect(FromWx(inputBuilderWindow->GetRect()));
		inputBuilderWindow->Destroy();
		inputBuilderWindow = NULL;
	}
	winData.InputBWindowVisible(false);
}

void MolDisplayWin::menuWindowSurfaces(wxCommandEvent &/*event*/) {
	if(surfacesWindow) { // need to bring it to the front...
	  surfacesWindow->Raise();
	}
	else {
		surfacesWindow = new SurfacesWindow(this);
		surfacesWindow->SetSize(ToWx(winData.GetSurfacesWinRect()));
		surfacesWindow->Show();
	}
	winData.SurfacesWindowVisible(true);
}
void MolDisplayWin::CloseSurfacesWindow(void) {
	if(surfacesWindow) {
		winData.SetSurfacesWinRect(FromWx(surfacesWindow->GetRect()));
		surfacesWindow->Destroy();
		surfacesWindow = NULL;
	}
	winData.SurfacesWindowVisible(false);
}

void MolDisplayWin::menuWindowZMatrix(wxCommandEvent & /*event*/) {
	if (zMatrixWindow) {
		zMatrixWindow->Raise();
	} else {
		zMatrixWindow = new ZMatrixDialog(this);
		zMatrixWindow->Show();
	}
}

void MolDisplayWin::CloseZMatrixWindow() {
	if (!zMatrixWindow) return;
	zMatrixWindow->Destroy();
	zMatrixWindow = nullptr;
	ShowReferenceAtoms({}, {});
}

void MolDisplayWin::menuWindowTransitionState(wxCommandEvent & /*event*/) {
	if (transitionStateWindow) {
		transitionStateWindow->Raise();
	} else {
		transitionStateWindow = new TransitionStateDialog(this);
		transitionStateWindow->Show();
	}
}

void MolDisplayWin::CloseTransitionStateWindow() {
	if (!transitionStateWindow) return;
	transitionStateWindow->Destroy();
	transitionStateWindow = nullptr;
}

void MolDisplayWin::menuWindowConfirmTransition(wxCommandEvent & /*event*/) {
	if (confirmTransitionWindow) {
		confirmTransitionWindow->Raise();
	} else {
		const Frame * reactant = nullptr;
		const Frame * product = nullptr;
		if (transitionStateWindow) {
			reactant = transitionStateWindow->Reactant();
			product = transitionStateWindow->Product();
		}
		ConfirmTransition(reactant, product);
	}
}

void MolDisplayWin::ConfirmTransition(const Frame * reactant, const Frame * product) {
	if (!confirmTransitionWindow) {
		confirmTransitionWindow = new ConfirmTransitionDialog(this);
		confirmTransitionWindow->Show();
	}
	if (reactant && product) confirmTransitionWindow->SetEnds(reactant, product);
	confirmTransitionWindow->Raise();
}

void MolDisplayWin::CloseConfirmTransitionWindow() {
	if (!confirmTransitionWindow) return;
	confirmTransitionWindow->Destroy();
	confirmTransitionWindow = nullptr;
}

void MolDisplayWin::StartDrawing() {
	ShowToolbar(true);
	wxCommandEvent tool(wxEVT_TOOL, MMP_TOOL_HAND);
	OnToggleTool(tool);
	if (!BuilderTool->IsPaletteVisible()) ToggleBuilderPalette();
}

void MolDisplayWin::StartSelecting() {
	ShowToolbar(true);
	wxCommandEvent tool(wxEVT_TOOL, MMP_TOOL_LASSO);
	OnToggleTool(tool);
}

void MolDisplayWin::RemoveFrames(const std::vector<const Frame *> & frames) {
	if (frames.empty()) return;
	StopAnimations();
	// A snapshot points to its frame, which may be one of these
	mUndoBuffer.Clear();
	for (long i = MainData->GetNumFrames(); i-- > 0;)
		if (std::find(frames.begin(), frames.end(), MainData->GetFrame(i)) != frames.end()) {
			MainData->SetCurrentFrame(i + 1);
			MainData->DeleteFrame();
		}
}

void MolDisplayWin::SetUpSaddleSearch() {
	wxCommandEvent unused;
	menuWindowInput_builder(unused);
	inputBuilderWindow->SetUpSaddleSearch();
}

void MolDisplayWin::SetUpFrequencies() {
	wxCommandEvent unused;
	menuWindowInput_builder(unused);
	inputBuilderWindow->SetUpFrequencies();
}

void MolDisplayWin::menuWindowZMatrixCalc(wxCommandEvent &/*event*/) {
	if(zMatCalcDlg) { // need to bring it to the front...
		zMatCalcDlg->Raise();
	} else {
		zMatCalcDlg = new ZMatrixCalculator(this);
		//Since this window is not resizeable leave the width and height alone
		wxRect temp = ToWx(winData.GetZMatWinRect());
		temp.width = temp.height = -1;
		zMatCalcDlg->SetSize(temp);
		zMatCalcDlg->Show();
	}
	winData.ZMatWindowVisible(true);
}
void MolDisplayWin::CloseZMatrixCalc(void) {
	if(zMatCalcDlg) {
		winData.SetZMatWinRect(FromWx(zMatCalcDlg->GetRect()));
		zMatCalcDlg->Destroy();
		zMatCalcDlg = NULL;
	}
	winData.ZMatWindowVisible(false);
}

/**
 * This function regenerates symmetry dependent atoms and should be called
 * whenever anything to do with atoms is changed.  It deletes all non-symmetry
 * unique atoms and uses the current point group to recreate them based on
 * the remaining unique atoms.
 */
void MolDisplayWin::RegenerateSymmetryDependent() {

	Frame *lFrame = MainData->GetCurrentFramePtr();

	// Index through the frame: deleting an atom changes the storage.
	for (long i = lFrame->GetNumAtoms() - 1; i >= 0; i--) {
		if (!lFrame->GetAtom(i).IsSymmetryUnique()) {
			MainData->DeleteAtom(i, false);
		}
	}

	MainData->GenerateSymmetryDependentAtoms(false);

	// We changed the atoms, so we better update the bonds.
	lFrame->SetBonds(Prefs, true, ProgressInd.get(), false);
}

void MolDisplayWin::menuWindowSpectra(wxCommandEvent & /*event*/) {
	if (spectraWindow) {
		spectraWindow->Raise();
	} else {
		spectraWindow = new SpectraDialog(this);
		spectraWindow->Show();
	}
}
void MolDisplayWin::OnSpectraWindowUpdate(wxUpdateUIEvent & event) {
	event.Enable(!MainData->GetCurrentFramePtr()->GetSpectrumData().Empty());
}
void MolDisplayWin::CloseSpectraWindow(void) {
	if (spectraWindow) {
		spectraWindow->Destroy();
		spectraWindow = NULL;
		ShowAtomHalos({});
	}
}

void MolDisplayWin::menuViewColorFragments(wxCommandEvent & /*event*/) {
	ShowFragments(!mColorByFragment, mPickedFragments);
}

void MolDisplayWin::OnColorFragmentsUpdate(wxUpdateUIEvent & event) {
	const bool fragments = MainData->HasFragmentation();
	event.Enable(fragments);
	event.Check(fragments && mColorByFragment);
}

void MolDisplayWin::menuWindowFragments(wxCommandEvent & /*event*/) {
	ShowFragments(true, mPickedFragments);
	if (fragmentsWindow) {
		fragmentsWindow->Raise();
	} else {
		fragmentsWindow = new FragmentsDialog(this);
		fragmentsWindow->Show();
	}
}

void MolDisplayWin::OnFragmentsWindowUpdate(wxUpdateUIEvent & event) {
	event.Enable(MainData->HasFragmentation() || mmp::CanFragment(*MainData->GetCurrentFramePtr()));
}

void MolDisplayWin::CloseFragmentsWindow(void) {
	if (fragmentsWindow) {
		fragmentsWindow->Destroy();
		fragmentsWindow = nullptr;
		ShowFragments(mColorByFragment, {});
	}
}

/// Whether the Orbitals window has something to list for this frame.
static bool HasOrbitals(const Frame & frame) { return !frame.GetOrbitalSetVector().empty(); }

void MolDisplayWin::menuWindowOrbitals(wxCommandEvent & /*event*/) {
	// An optimization often has them at its last geometry only.
	if (!HasOrbitals(*MainData->GetCurrentFramePtr())) {
		for (long frame = MainData->GetNumFrames(); frame > 0; frame--) {
			if (HasOrbitals(*MainData->GetFrame(frame - 1))) {
				ChangeFrames(frame);
				break;
			}
		}
	}
	if (orbitalsWindow) {
		orbitalsWindow->Raise();
	} else {
		orbitalsWindow = new OrbitalsDialog(this);
		orbitalsWindow->Show();
	}
}

void MolDisplayWin::OnOrbitalsWindowUpdate(wxUpdateUIEvent & event) {
	bool any = false;
	for (long i = 0; MainData->GetBasisSet() && !any && i < MainData->GetNumFrames(); i++)
		any = HasOrbitals(*MainData->GetFrame(i));
	event.Enable(any);
}

void MolDisplayWin::CloseOrbitalsWindow() {
	if (orbitalsWindow) {
		orbitalsWindow->Destroy();
		orbitalsWindow = nullptr;
	}
}

void MolDisplayWin::OrbitalSurfaceChanged() {
	if (surfacesWindow) surfacesWindow->Reset();
	UpdateModelDisplay();
}

void MolDisplayWin::ShowInSurfacesWindow(const Surface * surface) {
	wxCommandEvent unused;
	menuWindowSurfaces(unused);
	Frame * frame = MainData->GetCurrentFramePtr();
	for (long i = 0; i < frame->GetNumSurfaces(); i++)
		if (frame->GetSurface(i) == surface) surfacesWindow->ShowSurface(i);
}

void MolDisplayWin::ShowFragments(bool colorByFragment, const std::vector<long> & picked) {
	SetFragmentView(colorByFragment, picked);
	glCanvas->Draw();
}

void MolDisplayWin::FragmentsChanged() {
	if (fragmentsWindow) fragmentsWindow->FrameChanged();
	InvalidateScene();
	glCanvas->Draw();
}

void MolDisplayWin::SetFragments(const mmp::Fragmentation & fragmentation) {
	Frame * frame = MainData->GetCurrentFramePtr();
	if (!fragmentation.FitsAtoms(static_cast<std::size_t>(frame->GetNumAtoms()))) return;
	CreateFrameSnapShot();
	frame->SetFragmentation(fragmentation);
	// The picks are numbers of the old fragments.
	SetFragmentView(true, {});
	FragmentsChanged();
	if (inputBuilderWindow) inputBuilderWindow->FrameChanged();
	Dirtify();
}

/**
 * This function should be called whenever anything to do with atoms is
 * changed.  It triggers symmetry dependent atoms to be regenerated, if
 * necessary, updates related windows, and optionally redraws the frame.
 * @param updateCoordsWin True to refresh the coordinates display.
 * @param updateDisplay True to redraw the OpenGL canvas.
 */
void MolDisplayWin::AtomsChanged(bool updateCoordsWin, bool updateDisplay) {

	if (InSymmetryEditMode()) {
		RegenerateSymmetryDependent();
		MainData->SymmetrizeCoordinates(wxGetMouseState().LeftIsDown());
	}

	if (updateCoordsWin && coordsWindow) coordsWindow->FrameChanged();
	if (bondsWindow) bondsWindow->ResetList();
	if (surfacesWindow) surfacesWindow->Reset();
	if (updateDisplay) FrameChanged();
	else {
		if (spectraWindow) spectraWindow->FrameChanged();
		if (fragmentsWindow) fragmentsWindow->FrameChanged();
		if (orbitalsWindow) orbitalsWindow->FrameChanged();
		if (zMatrixWindow) zMatrixWindow->FrameChanged();
		if (transitionStateWindow) transitionStateWindow->FrameChanged();
		if (confirmTransitionWindow) confirmTransitionWindow->FrameChanged();
		if (inputBuilderWindow) inputBuilderWindow->FrameChanged();
	}

	Dirtify();

}

void MolDisplayWin::BondsChanged(void) {
	if (bondsWindow) bondsWindow->ResetList();
	FrameChanged();
}

//scan the new frame changing any mode bits for consistency
void MolDisplayWin::FrameChanged(void) {
	//Check for and update any surfaces depending on the screen plane
	for (long iSurf = 0; iSurf < MainData->GetCurrentFramePtr()->GetNumSurfaces(); iSurf++)
		MainData->GetCurrentFramePtr()->GetSurface(iSurf)->RotateEvent(MainData);
	UpdateModelDisplay();
	Dirtify();
	AdjustMenus();
	if (spectraWindow) spectraWindow->FrameChanged();
	if (fragmentsWindow) fragmentsWindow->FrameChanged();
	if (orbitalsWindow) orbitalsWindow->FrameChanged();
	if (zMatrixWindow) zMatrixWindow->FrameChanged();
	if (transitionStateWindow) transitionStateWindow->FrameChanged();
	if (confirmTransitionWindow) confirmTransitionWindow->FrameChanged();
	if (inputBuilderWindow) inputBuilderWindow->FrameChanged();
}
void MolDisplayWin::ChangeFrames(long NewFrame) {
	if ((NewFrame>0)&&(NewFrame<=MainData->GetNumFrames())) {
		MainData->SetCurrentFrame(NewFrame);
		MainData->ResetRotation();
		FrameChanged();

		if (coordsWindow) coordsWindow->FrameChanged();
		if (bondsWindow) bondsWindow->ResetList();
		if (energyPlotWindow) energyPlotWindow->FrameChanged();
		if (frequenciesWindow) frequenciesWindow->FrameChanged();
		if (surfacesWindow) surfacesWindow->Reset();
		if (zMatCalcDlg) zMatCalcDlg->UpdateValues();
		myStatus->SetScrollBarValue((int) MainData->GetCurrentFrame()-1);
	}
}

void MolDisplayWin::ShowStatusText(const wxString& label) {
	status_timer.Start(5000, true);
	myStatus->SetStatusText(label);
}

void MolDisplayWin::OnStatusTimer(wxTimerEvent& /*event*/) {
	UpdateFrameText();
}

void MolDisplayWin::ModeChanged(void) {
	StopAnimations();
	if(frequenciesWindow != NULL) {
		frequenciesWindow->ModeChanged();
	}
	if(!MainData->GetDrawMode()) {
		MainData->SetDrawMode(true);
		menuView->Check(MMP_SHOWMODE, true);
	}
	ResetModel(false);
	Dirtify();
}
void MolDisplayWin::ChangeModes(long NewMode) {
	if(NewMode >= 0 && NewMode < MainData->GetCurrentFramePtr()->GetFrequencies()->GetNumModes()) {
		MainData->GetCurrentFramePtr()->GetFrequencies()->CurrentMode = NewMode;
		ModeChanged();
	}
}
#include <iostream>
void MolDisplayWin::UpdateFrameText(void) {
	// Add a little information
	wxString output;
	bool WriteEnergy=true;
	const VibRec * vibs = MainData->GetCurrentFramePtr()->GetFrequencies();
	if (vibs && MainData->GetDrawMode()) {
		const std::string frequency = vibs->GetFrequencyText(vibs->GetCurrentMode());
		if (!frequency.empty()) {
			wxString str(frequency.c_str(), wxConvUTF8);
			output.Printf(wxT("Freq=%s"), str.c_str());
			WriteEnergy = false;
		}
	}
	if (WriteEnergy) {
		double  Energy = 0.0;
		EnergyOptions * lEOpts = Prefs->GetEnergyOptions();
		GraphOptions * lPOpts = Prefs->GetGraphOptions();
		float   UnitFactor = 1.0;
		if (lEOpts->GetDisplayUnits() == EnergyUnit::kKCalPerMole) UnitFactor = kHartreeTokCalPMol;
		if (lEOpts->PlotMPEnergy())
			Energy = (MainData->GetCurrentFramePtr()->GetMP2Energy()-lEOpts->GetY1Zero())*UnitFactor;
		else if (lEOpts->PlotEnergy())
			Energy = (MainData->GetCurrentFramePtr()->GetEnergy()-lEOpts->GetY1Zero())*UnitFactor;
		else if (lEOpts->PlotKEnergy())
			Energy = (MainData->GetCurrentFramePtr()->GetKineticEnergy()-lEOpts->GetY2Zero())*UnitFactor;
		else if (lEOpts->PlotPEnergy())
			Energy = (MainData->GetCurrentFramePtr()->GetEnergy() - MainData->GetCurrentFramePtr()->GetKineticEnergy()-lEOpts->GetY1Zero())*UnitFactor;
		if (Energy != 0.0) {
			output.Printf(wxT("E=%.*f"), lEOpts->GetNumDigits(), Energy);
		}
		if (lPOpts->PlotRMSGradient()) {
			wxString temp;
			temp.Printf(wxT(" RMS=%.*f"), lEOpts->GetNumDigits(),
					MainData->GetCurrentFramePtr()->GetRMSGradient()-lEOpts->GetY2Zero());
			output += temp;
		} else if (lPOpts->PlotMaxGradient()) {
			wxString temp;
			temp.Printf(wxT(" Max Grad=%.*f"), lEOpts->GetNumDigits(),
					MainData->GetCurrentFramePtr()->GetMaxGradient()-lEOpts->GetY2Zero());
			output += temp;
		} else if (lPOpts->PlotBondLength()) {
			long a1, a2;
			float bLength;
			a1 = lPOpts->Get1stAtom();
			a2 = lPOpts->Get2ndAtom();
			if (MainData->GetCurrentFramePtr()->GetBondLength(a1, a2, &bLength)) {
				wxString temp;
				temp.Printf(wxT(" Bond %ld-%ld=%.*f"), a1+1, a2+1,
						lEOpts->GetNumDigits(), bLength-lEOpts->GetY2Zero());
				output += temp;
			}
		} else if (lPOpts->PlotBondAngle()) {
			long a1, a2, a3;
			float bAngle;
			a1 = lPOpts->Get1stAtom();
			a2 = lPOpts->Get2ndAtom();
			a3 = lPOpts->Get3rdAtom();
			if (MainData->GetCurrentFramePtr()->GetBondAngle(a1, a2, a3, &bAngle)) {
				wxString temp;
				temp.Printf(wxT(" Angle %ld-%ld-%ld=%.*f"), a1+1, a2+1, a3+1,
						lEOpts->GetNumDigits(), bAngle-lEOpts->GetY2Zero());
				output += temp;
			}
		}
	}
	wxString ft;
	ft.Printf(wxT(" Frame %ld of %ld"), MainData->GetCurrentFrame(), MainData->GetNumFrames());
	output += ft;

	myStatus->SetStatusText(output);
}

/**
 * This function redraws the scene, essentially.  Use this to do a barebones
 * refresh.  If any data has changed, use a more specific function like
 * AtomsChanged or BondsChanged.
 */
void MolDisplayWin::UpdateModelDisplay(void) {
	UpdateFrameText();
	ReleaseLists();
	glCanvas->Draw();
}

void MolDisplayWin::ResetView(void) {
	//Check for and update any surfaces depending on the screen plane
	for (long iSurf = 0; iSurf < MainData->GetCurrentFramePtr()->GetNumSurfaces(); iSurf++)
		MainData->GetCurrentFramePtr()->GetSurface(iSurf)->RotateEvent(MainData);
	//Check the select state
	mHighliteState = false;
	for (long i=0; i<MainData->GetCurrentFramePtr()->GetNumAtoms(); i++) {
		if (MainData->GetCurrentFramePtr()->GetAtom(i).GetSelectState()) {
			mHighliteState = true;
			break;
		}
	}
	/* glCanvas->UpdateGLView(); */
	glCanvas->Draw();
}

void MolDisplayWin::ResetModel(bool Center) {
	if (Center) {
		MainData->CenterModelWindow();
		MainData->SetMoleculeSize(1.25*(MainData->GetMaxSize()+1.0));
	}
	MainData->ResetRotation();
	//Check for and update any surfaces depending on the screen plane
	for (long iSurf = 0; iSurf < MainData->GetCurrentFramePtr()->GetNumSurfaces(); iSurf++)
		MainData->GetCurrentFramePtr()->GetSurface(iSurf)->RotateEvent(MainData);
	ReleaseLists();
	// Reset the frame scroll bar
	myStatus->SetScrollBar((int)MainData->GetCurrentFrame()-1, (int)MainData->GetNumFrames());
	UpdateFrameText();

	glCanvas->Draw();
	if (spectraWindow) spectraWindow->FrameChanged();
	if (fragmentsWindow) fragmentsWindow->FrameChanged();
	if (orbitalsWindow) orbitalsWindow->FrameChanged();
	if (zMatrixWindow) zMatrixWindow->FrameChanged();
	if (transitionStateWindow) transitionStateWindow->FrameChanged();
	if (confirmTransitionWindow) confirmTransitionWindow->FrameChanged();
	if (inputBuilderWindow) inputBuilderWindow->FrameChanged();

	// This is commented out because this function's called on file open,
	// when the scene is definitely not dirty.
	/* Dirtify(); */

	AdjustMenus();
}

void MolDisplayWin::ResetAllWindows(void) {
	ResetModel(false);
	
	//force updates for all the child windows
	if (coordsWindow) coordsWindow->FrameChanged();
	if (bondsWindow) bondsWindow->ResetList();
	if (energyPlotWindow) energyPlotWindow->RegenData();
	if (frequenciesWindow) frequenciesWindow->FrameChanged();
	if (zMatCalcDlg) zMatCalcDlg->UpdateValues();
	
}
void MolDisplayWin::BeginOperation(void) {
	ProgressInd = Progress::Create();
	if (!ProgressInd) throw MemoryError();
	OperationInProgress = true;
}
void MolDisplayWin::FinishOperation(void) {
	ProgressInd.reset();
	OperationInProgress = false;
}
void MolDisplayWin::AbortOpen(const char * msg) {
	//On non-Mac systems we don't close the last window, instead
	//reinitialize the window data and leave open
#ifndef __WXMAC__
	MpApp & app = wxGetApp();
	if (app.WindowCount() <= 1) {
		//This is the last window! Clear it out, but leave it open
		delete MainData;
		MainData = new MoleculeData(this);
		delete Prefs;
		Prefs = new WinPrefs;
		*Prefs = *gPreferences;
		Dirtify();
		SetTitle(wxT("Untitled"));
		SetName(wxT("Untitled"));
	} else
#endif
	{
		Close(true);
	}

	MMP_LOG_INFO("Open aborted: %s", msg ? msg : "(no message)");
	if (msg != NULL) MessageAlert(msg);
} /* AbortOpen */

long MolDisplayWin::OpenFile(wxString fileName, float offset, bool flip, bool append) {
	//This is modeled on OpenTextFile in the Mac version
	long                test=0;
	TextFileType type = kUnknown;

	const std::string path(fileName.mb_str(wxConvUTF8));
	const auto start = std::chrono::steady_clock::now();
	bool aborted = false;
	// Appending keeps the molecule that is open; a failed append adds nothing to it.
	const auto refuse = [this, append](const char * message) {
		if (!append)
			AbortOpen(message);
		else if (message)
			MessageAlert(message);
	};
	FILE * myfile = fopen(fileName.mb_str(wxConvUTF8), "rb");
	if (myfile == NULL) {
		MMP_LOG_INFO("Unable to open %s", path.c_str());
		if (append)
			AbortOpen("Unable to open the requested file.");
		else
			MessageAlert("Unable to open the requested file.");
		return 0;
	}
	BufferFile * Buffer = NULL;
	try {
		Buffer = new BufferFile(myfile, false);
		//this is temporary, they are supposed to come from the open file dialog
		long flipval = 1;
		if (flip) flipval = -1;
		
		// Attempt to identify the file type by looking for key words
		type = Buffer->GetFileType((const char *) fileName.mb_str(wxConvUTF8));
		if (type == kUnknown) {
			Buffer->SetFilePos(0);
			char header[kMaxLineLength];
			Buffer->Read(header, sizeof(char) * 20);
			header[20] = '\0';
			if (strcmp(header, "BMBm") == 0 || strcmp(header, "mBMB") == 0) {
				if (append) MessageAlert("Version 6 and later does not support the MacMolPlt binary format. Please convert to CML with version 5.6 and try again.");
				else AbortOpen("Version 6 and later does not support the MacMolPlt binary format. Please convert to CML with version 5.6 and try again.");
			} else {
				if (FindKeyWord(header, "\\rtf", 4) >= 0)
					wxLogMessage(_("This file appears to be an RTF file. MacMolPlt requires all "
								   "text files to be in the plain text format."));
				//unicode test
				else if ((header[0]<9)||(header[0] > 126))
					wxLogMessage(_("This file appears to be a binary or unicode file. MacMolPlt requires all input files to be in the plain text format."));
				else if (!gGoldenDumpMode && !gRenderImageMode) {	// no dialogs when running headless
					SelectFileType lSelector(this);
					
					lSelector.LoadFile(fileName);
					int rcode = lSelector.ShowModal();
					if (rcode == wxID_OK) {
						type = (TextFileType) lSelector.GetFileType();
					}
				}
			}
		}
		MMP_LOG_INFO("Reading %s (file type %d)", path.c_str(), static_cast<int>(type));
		BeginOperation();
		FileReader reader(MainData, Prefs, ProgressInd.get());
		reader.SetSourcePath(std::string(fileName.mb_str(wxConvUTF8)));
		// EFP fragments the file doesn't define come from the builder's library.
		reader.SetFragmentLookup([](const std::string & name, std::string & libraryName,
									std::string & definition) {
			Structure * struc = BuilderTool->FindFragment(name);
			if (!struc) return false;
			libraryName = struc->FragName;
			definition = struc->frag_def;
			return true;
		});
		if (type == CMLFile) {
			if (!append) {
				test = OpenCMLFile(Buffer);
				if (test == 0) AbortOpen(NULL);
			}
		} else if (FileReader::CanRead(type)) {
			test = reader.Read(Buffer, type, append, flipval, offset);
		} else if (!append) {	//Unknown file type
			AbortOpen(NULL);
		}
		// A reader that gave up leaves closing or resetting the window to us.
		if (reader.Aborted()) {
			aborted = true;
			refuse(reader.AbortMessage());
		}
	}
	catch (const std::bad_alloc &) {//Out of memory error
		if (!append)
			AbortOpen("Not enough memory to open the file. Aborted!");
	} catch (const MemoryError &) {
		if (!append)
			AbortOpen("Not enough memory to open the file. Aborted!");
	} catch (UserCancel) {
		if (!append)
			AbortOpen("File open canceled by user");
	} catch (const DataError & error) {
		refuse(FileReader::DamageMessage(error).c_str());
	} catch (const FileError & error) {
		refuse(FileReader::DamageMessage(error).c_str());
	} catch (...) {
		MMP_LOG_CAUGHT("opening a file");
		if (!append)
			AbortOpen("Unknown error reading the selected file. File open aborted.");
	}
	if (Buffer) delete Buffer;      //Done reading so free up the buffer
	fclose(myfile);					//Text files are not used after opening so close it immediately
	FinishOperation();				//Close the progress dialog, if opened

	// MainData is only this file's when the read succeeded.
	if (test > 0 && !aborted) {
		const Frame * frame = MainData->GetCurrentFramePtr();
		MMP_LOG_INFO(
			"Read %s: %ld frames, %ld atoms in the current one, %.0f ms", path.c_str(),
			MainData->GetNumFrames(), frame ? frame->GetNumAtoms() : 0L,
			std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start)
				.count());
	} else {
		MMP_LOG_INFO("Reading %s failed", path.c_str());
	}

	if (test && !append) {//Note test is left 0 if any exception occurs(which causes Window to be deleted)
		openedPath = fileName; // before ResetModel, which tells the subwindows
		if ((type != CMLFile) || (test < 10)) ResetModel(true);
		else ResetModel(false);

		// Set the path for saving changes
		if(type == CMLFile) {
			currFilePath = fileName;
		} else {
			currFilePath = wxT("");
		}
	}
	if (append) {
		if ((type != CMLFile) || (test < 10)) ResetModel(true);
	}

	ShowToolbar(Prefs->ToolbarShown());
	menuBuild->Check(MMP_SHOW_TOOLBAR, Prefs->ToolbarShown());

	return test;
}

long MolDisplayWin::OpenCMLFile(BufferFile * Buffer, bool readPrefs, bool readWindows) {
	bool localprogress=false;
	if (!ProgressInd) {
		localprogress = true;
		BeginOperation();
	}
	ProgressInd->ChangeText("Reading CML file...");
	long test = 0;
	if (readWindows) {
		//This option reads in the saved window rects (if any) and the state of 
		//the various subwindows. This option is normally only run when reading in
		//a file to a new window.
		test = MainData->OpenCMLFile(Buffer, Prefs, &winData, ProgressInd.get(), readPrefs);
		if (test) {
			SetSize(ToWx(winData.GetMolWinRect()));
			if (Prefs->ToolbarShown()) {
				ShowToolbar();
				menuBuild->Check(MMP_SHOW_TOOLBAR, Prefs->ToolbarShown());
				
				wxCommandEvent foo;
				foo.SetId(MMP_TOOL_HAND);
				OnToggleTool(foo);
			}
			wxCommandEvent foo;	//just a placeholder so we can call the menu event functions
			if (winData.BondsWindowVisible()) menuWindowBonds(foo);
			if (winData.CoordsWindowVisible()) menuWindowCoordinates(foo);
			if (winData.EnergyWindowVisible()) menuWindowEnergy_plot(foo);
			if (winData.FreqWindowVisible()) menuWindowFrequencies(foo);
			if (winData.InputBWindowVisible()) menuWindowInput_builder(foo);
			if (winData.SurfacesWindowVisible()) menuWindowSurfaces(foo);
				//I don't think the prefs window should reopen automatically?
			if (winData.PrefsWindowVisible()) winData.PrefsWindowVisible(false);
			if (winData.ZMatWindowVisible()) menuWindowZMatrixCalc(foo);
			if (Prefs->isAutoRotating()) menuViewToggleAutoRotation(foo);
			Raise();
		}
	} else
		test = MainData->OpenCMLFile(Buffer, Prefs, NULL, ProgressInd.get(), readPrefs);
	for (long i=0; i<MainData->GetCurrentFramePtr()->GetNumAtoms(); i++) {
		if (MainData->GetCurrentFramePtr()->GetAtom(i).GetSelectState()) {
			mHighliteState = true;
			break;
		}
	}
	if (readPrefs && test >= 10) {
		//Update the canvas since a CMLfile reads in user preferences
		glCanvas->SetCurrent();
		DoPrefDependent();
	}
	if (localprogress) FinishOperation();
	return test;
}
/// Moves or shrinks a saved window rectangle so it is on a connected display.
void ValidateRectOnDisplays(wxRect & testRect) {
	bool valid = false;
		//bah... wxDisplay is not implemented on all platforms (doesn't seem to 
		//be active on Windoze with wx 2.6.3)
	int displayCount = 1;
#if wxUSE_DISPLAY
	displayCount = wxDisplay::GetCount();
#endif
	for (int i=0; i<displayCount; i++) { //iterate over the displays
		//retrieve the usable rect for this display
		//In theory wx 2.8 has a GetClientArea function that is equivelant to wxGetClientDisplayRect
		//however in 2.8.0 it doesn't properly account for the Mac menu bar
		wxRect displayRect;
		if (i == 0) {
			displayRect = wxGetClientDisplayRect();
		} else {
#if wxUSE_DISPLAY
	//There is no else here because of the #if above
			wxDisplay iDisplay(i);
			displayRect = iDisplay.GetGeometry();
#endif
		}
		//Test the sample rect to see if it lies (at least partially) on this display
		if (testRect.x >= displayRect.x &&
		    testRect.y >= displayRect.y &&
		    testRect.x < (displayRect.x + displayRect.width) &&
		    testRect.y < (displayRect.y + displayRect.height)) {
			//ok rect tests within this window
			//now test the size to make sure the window can be placed fully on this screen
			if (testRect.width < 1) testRect.width = -1;
			else if (testRect.width > displayRect.width) testRect.width = displayRect.width;
			if (testRect.height < 1) testRect.height = -1;
			else if (testRect.height > displayRect.height) testRect.height = displayRect.height;
			valid = true;
			break;
		} else if (displayCount == 1) {
			//work around issue in wx not defaulting the window size correctly
			if (testRect.x < displayRect.x) testRect.x = displayRect.x;
			if (testRect.y < displayRect.y) testRect.y = displayRect.y;
			if (testRect.x >= (displayRect.x + displayRect.width)) testRect.x = displayRect.x;
			if (testRect.y >= (displayRect.y + displayRect.height)) testRect.y = displayRect.y;
			valid = true;
		}
	}
	if (!valid) {
		testRect.x = testRect.y = testRect.width = testRect.height = -1;
	}
}
void MolDisplayWin::UpdateWindowData(void) {
	winData.SetMolWinRect(FromWx(GetRect()));
	if (bondsWindow != NULL) {
		winData.BondsWindowVisible(true);
		winData.SetBondsWinRect(FromWx(bondsWindow->GetRect()));
	} else winData.BondsWindowVisible(false);
	if (coordsWindow != NULL) {
		winData.CoordsWindowVisible(true);
		winData.SetCoordsWinRect(FromWx(coordsWindow->GetRect()));
	} else winData.CoordsWindowVisible(false);
	if (energyPlotWindow != NULL) {
		winData.EnergyWindowVisible(true);
		winData.SetEnergyWinRect(FromWx(energyPlotWindow->GetRect()));
	} else winData.EnergyWindowVisible(false);
	if (frequenciesWindow != NULL) {
		winData.FreqWindowVisible(true);
		winData.SetFrequencyWinRect(FromWx(frequenciesWindow->GetRect()));
	} else winData.FreqWindowVisible(false);
	if (surfacesWindow != NULL) {
		winData.SurfacesWindowVisible(true);
		winData.SetSurfacesWinRect(FromWx(surfacesWindow->GetRect()));
	} else winData.SurfacesWindowVisible(false);
	if (inputBuilderWindow != NULL) {
		winData.InputBWindowVisible(true);
		winData.SetInputBWinRect(FromWx(inputBuilderWindow->GetRect()));
	} else winData.InputBWindowVisible(false);
	if (prefsDlg != NULL) {
		winData.PrefsWindowVisible(true);
		winData.SetPrefsWinRect(FromWx(prefsDlg->GetRect()));
	} else winData.PrefsWindowVisible(false);
	if (zMatCalcDlg != NULL) {
		winData.ZMatWindowVisible(true);
		winData.SetZMatWinRect(FromWx(zMatCalcDlg->GetRect()));
	} else winData.ZMatWindowVisible(false);
}
void MolDisplayWin::SetDefaultWindowData(void) {
	//first make sure the data is up to date
	UpdateWindowData();
	//copy it onto to the defaults
	gWindowDefault = winData;
	//Now save the user preferences (no way to save only the window data)
	gPreferences->WriteUserPrefs(UserPrefsPath());
}

void MolDisplayWin::OnRotateTimer(wxTimerEvent& /*event*/) {

	wxMouseEvent mouse_event = wxMouseEvent(wxEVT_MOTION);
	mouse_event.m_leftDown = true;
	int z;
	Prefs->GetAutoRotationVector(inertia.x, inertia.y, z);
	Rotate(mouse_event);
}

void MolDisplayWin::Rotate(wxMouseEvent &event) {

	wxPoint q, sphereCenter;
	int dx, dy;
	Matrix4D rotationMatrix, tempcopyMatrix;
	wxRect sphereRect;
	int hsize, vsize, sphereRadius;
	bool UpdateSurface = false;

	/* glCanvas->SetCurrent(); */
	
	// Some surfaces need to be adjusted for the new screen plane.
	for (long iSurf = 0; iSurf < MainData->GetCurrentFramePtr()->GetNumSurfaces(); iSurf++)
		UpdateSurface = UpdateSurface || MainData->GetCurrentFramePtr()->GetSurface(iSurf)->NeedsUpdateDuringRotation();

	wxRect DisplayRect = glCanvas->GetRect();
	hsize = DisplayRect.GetWidth();
	vsize = DisplayRect.GetHeight();

	/* Figure out where to place the Virtual Sphere cue. */
	sphereCenter.x = hsize/2;
	sphereCenter.y = vsize/2;
	if (sphereCenter.x >= sphereCenter.y)
		sphereRadius   = ((float) (sphereCenter.x)*0.9);
	else
		sphereRadius   = ((float) (sphereCenter.y)*0.9);
	hsize = std::max(hsize, vsize);
	sphereRect.SetHeight(sphereRadius);
	sphereRect.SetWidth(sphereRadius);
	sphereRect.SetX(sphereCenter.x - sphereRadius);
	sphereRect.SetY(sphereCenter.y - sphereRadius);

	// If this mouse event was generated because the user pressed a button
	// down, we reset any autorotation, clear the inertia, and record the
	// position.
	if (event.ButtonDown()) {

		// The mouse position is normally easy to calculate.  However, if the
		// event was generated by the programmer, the position is (0,0), in
		// which case we must determine the real mouse position.
		mouse_start = event.GetPosition();
		if (mouse_start.x == 0 && mouse_start.y == 0) {
			mouse_start = ScreenToClient(wxGetMousePosition());
		}
		//not sure that the following clear is needed.
	//	inertia.x = 0;
	//	inertia.y = 0;
		if (rotate_timer.IsRunning()) {
			rotate_timer.Stop();
			Prefs->SetAutoRotating(false);
		}
	}
	
	// For some reason the mouse position isn't always correct if the click
	// brought focus to the window.
	else if (window_just_focused) {
		mouse_start = ScreenToClient(wxGetMousePosition());
		window_just_focused = false;
	}
	
	// Now, if we're dragging we've got to do a bit of work.
	else if (event.Dragging()) {

		// We're going to need to compare the current mouse position with
		// the previous mouse position to figure out how much to transform.
		// So, we'll need to figure out the current mouse position.


		// If autorotation is going on, the actual mouse position isn't really
		// what we want.  Instead, we pretend that the mouse position is the
		// previous mouse position plus the inertial direction.
		if (rotate_timer.IsRunning()) {
			dx = inertia.x;
			dy = inertia.y;
			mouse_start = sphereCenter;
			q.x = mouse_start.x + inertia.x;
			q.y = mouse_start.y + inertia.y;
		}
		
		// If no autorotation is happening, the mouse position can be retrieved
		// by normal means.
		else {
			q = event.GetPosition();
			dx = q.x - mouse_start.x;
			dy = q.y - mouse_start.y;
			inertia.x = dx;
			inertia.y = dy;
		}

		// Don't do any work if there wasn't any mouse movement.
		if (dx != 0 || dy != 0) {

			// The right mouse button or Command-{Left,Middle} produces a 
			// translation along screen spaces axes.
			if (event.CmdDown() || event.RightIsDown()) {

				// If shift is also held down, we depth-translate along the
				// viewing direction.
				if (event.ShiftDown()) {
					float factor = 1.2f * MainData->GetMoleculeSize() / hsize;
					const Matrix4D & view_rotation = MainData->GetRotationMatrix();
					CPoint3D eye_z_in_obj(view_rotation[0][2],
							              view_rotation[1][2],
										  view_rotation[2][2]);

					eye_z_in_obj *= -inertia.y * factor;
					CPoint3D center = MainData->GetCentroid();
					center -= eye_z_in_obj;
					MainData->SetModelCenter(&center);
				}
				
				// Otherwise we move in proportion to the window size along
				// the screen's x- and y-axes.
				else {
					float factor = 1.2f * MainData->GetMoleculeSize() / hsize;
					const Matrix4D & view_rotation = MainData->GetRotationMatrix();
					CPoint3D eye_x_in_obj(view_rotation[0][0],
							              view_rotation[1][0],
										  view_rotation[2][0]);
					CPoint3D eye_y_in_obj(view_rotation[0][1],
							              view_rotation[1][1],
										  view_rotation[2][1]);

					eye_x_in_obj *= inertia.x * factor;
					eye_y_in_obj *= -inertia.y * factor;
					CPoint3D center = MainData->GetCentroid();
					center -= eye_x_in_obj;
					center -= eye_y_in_obj;
					MainData->SetModelCenter(&center);
				}
			}
			
			// {Left,Middle} click without Command/Control, at which we rotate or
			// z-translate.
			else {

				// Z-translate.
				if (event.ShiftDown() || event.MiddleIsDown()) {
					if (dy == 0) return;
					if (dy > 99) dy = 99;
					MainData->SetMoleculeSize(MainData->GetMoleculeSize() * (1.0 + 0.01*dy));
				}
				
				// Rotate.
				else {
					Matrix4D totalRotation;
					MainData->GetRotationMatrix(totalRotation);
					Camera::TrackballRotate(ToScreenPoint(mouse_start), ToScreenPoint(q),
											ToScreenPoint(sphereCenter), sphereRadius,
											totalRotation, rotationMatrix);

					// Concatenate the new rotation with the current rotation
					MultiplyMatrix(rotationMatrix, totalRotation, tempcopyMatrix);
					CopyMatrix(tempcopyMatrix, totalRotation);

					// Clean up the rotation matrix make the rotation part orthogonal and magnitude 1
					OrthogonalizeRotationMatrix (totalRotation);
					MainData->SetRotationMatrix(totalRotation);
				}
			}
			
			// Remember previous mouse point for next iteration.
			mouse_start = q;
		}

	}
	
	// If the user releases the Left button while still moving, we cause the
	// atoms to autorotate.
	else if (event.LeftUp() && Prefs->AutoRotationEnabled()) {
		if (abs(inertia.x) > 3 || abs(inertia.y) > 3) {
			rotate_timer.Start(33, false);
			Prefs->SetAutoRotating(true);
			Prefs->SetAutoRotationVector(inertia.x, inertia.y, 0);
		}
	}
	// No matter what mouse button/key combination we have, we update
	// any surfaces that depend on the screen plane.
	// This may update a little more than needed, but it needs to be here to handle the mouse wheel event
	if (UpdateSurface) {
		for (long iSurf = 0; iSurf < MainData->GetCurrentFramePtr()->GetNumSurfaces(); iSurf++)
			MainData->GetCurrentFramePtr()->GetSurface(iSurf)->RotateEvent(MainData);
	}
	
	/* Update the window */
	if (UpdateSurface) ReleaseLists();

	// If the scene is actively being rotated, we draw the atoms and some
	// rotation annotations (the renderer re-sorts transparent triangles).
	// For autorotation, a left mouse click is faked, but we don't want to
	// annotate then.
	if (event.LeftIsDown() && event.Dragging()) {
		do_rotate_annotation = true;
		glCanvas->Draw(MpGLCanvas::SceneUse::Reuse);
		do_rotate_annotation = false;
		Dirtify();
	}
	
	// Otherwise we do a plain drawing of the atoms.
	else {
		glCanvas->Draw(MpGLCanvas::SceneUse::Reuse);
	}

}

bool MolDisplayWin::IsRotating(void) {

	return rotate_timer.IsRunning();

}

void MolDisplayWin::SetWindowPreferences(WinPrefs *NewPrefs) {

	if (Prefs && Prefs != NewPrefs) {
		*Prefs = *NewPrefs;
	}

	glCanvas->SetCurrent();
	DoPrefDependent();
	ResetAllWindows();

}

void MolDisplayWin::SelectionChanged(bool mode) {
	if (coordsWindow)
		coordsWindow->UpdateSelection(mode);
	if (bondsWindow)
		bondsWindow->UpdateSelection(mode);
	UpdateSpectraSelection();
	Dirtify();
}

void MolDisplayWin::UpdateSpectraSelection() {
	if (spectraWindow) spectraWindow->SelectionChanged();
	if (zMatrixWindow) zMatrixWindow->SelectionChanged();
	if (transitionStateWindow) transitionStateWindow->SelectionChanged();
}

//The following is the amount of space to leave for the window sizing box used by
//many window maangers that takes some space away from the client area.
#define kMOLSCROLLOFFSET 16
#define kMOLSCROLLWIDTH	120
MolStatusBar::MolStatusBar(MolDisplayWin * p) : wxStatusBar(p, wxID_ANY), myParent(p),
				myScroll(NULL) {
	SetFieldsCount(2);
	const int widths[2] = {-1, kMOLSCROLLWIDTH + kMOLSCROLLOFFSET};
	SetStatusWidths(2, widths);

	myScroll = new wxScrollBar( this, MMP_FRAMESCROLLBAR, wxDefaultPosition, wxSize(kMOLSCROLLWIDTH, -1), wxSB_HORIZONTAL );
	//wxStatusBar sets its window style to small, I don't want a small
	//scroll bar so set its style to normal
	myScroll->SetWindowVariant(wxWINDOW_VARIANT_NORMAL);
	myScroll->SetScrollbar(0, 1, 1, 1);
}

void MolStatusBar::OnSize(wxSizeEvent & event) {
	if (!myScroll) return;
		//The size of the scroll bar is left fixed so we just move it around
	wxRect rect;
	GetFieldRect(1, rect);
	myScroll->Move(rect.x, rect.y);

	event.Skip();
}

void MolStatusBar::SetScrollBar(int pos, int range) {
	myScroll->SetScrollbar(pos, 1, range, 1);
}

void MolStatusBar::SetScrollBarValue(int pos) {
	myScroll->SetThumbPosition(pos);
}

void MolStatusBar::OnScrollBarChange(wxScrollEvent & event) {
	myParent->StopAnimations();
	myParent->ChangeFrames(event.GetPosition() + 1);
}

void MolDisplayWin::ChangeAtomOrder(long index) {
	//first make a list of the selected atoms to move.
	//we have to be careful since the initial index may move around as atoms are moved.
	long sel1atom=-1;
	for (long i=0; i < MainData->GetCurrentFramePtr()->GetNumAtoms(); i++) {
		if (MainData->GetCurrentFramePtr()->GetAtom(i).GetSelectState()) {
			sel1atom = i;
			break;
		}
	}
	if (sel1atom < 0) return;	//no selected atoms found
	if (sel1atom >= index) {
		//if we are moving atoms closer to the beginning of the list it is
		//simple as we just need to find each selected atom and move it.
		while (sel1atom >= 0) {
			MainData->ReorderAtomList(sel1atom, index);
			if (sel1atom == index) sel1atom ++;
			index++;
			long i = sel1atom;
			sel1atom = -1;
			for ( ; i<MainData->GetCurrentFramePtr()->GetNumAtoms(); i++) {
				if (MainData->GetCurrentFramePtr()->GetAtom(i).GetSelectState()) {
					sel1atom = i;
					break;
				}
			}
		}
	} else {
		//ok moving the atom later in the list. The catch is we don't want to process the
		//same atom twice and the initial atom may not stay put.
		MainData->ReorderAtomList(sel1atom, index);
		long skipstart = index;
		long skipcount = 1;
		while (sel1atom > 0) {
			long i = sel1atom;
			sel1atom = -1;
			for ( ; i<MainData->GetCurrentFramePtr()->GetNumAtoms(); i++) {
				if (i == skipstart) {
					i += skipcount;
					index++;
					while (MainData->GetCurrentFramePtr()->GetAtom(i).GetSelectState()) {
						//selected atoms immediately after the already moved atoms are fine
						//where they are.
						i++;
						index++;
					}
					continue;
				}
				if (MainData->GetCurrentFramePtr()->GetAtom(i).GetSelectState()) {
					sel1atom = i;
					break;
				}
			}
			if (sel1atom > 0)
				MainData->ReorderAtomList(sel1atom, index);
			if (sel1atom > index) index++;
			else {
				skipcount++;
				skipstart--;
			}
		}
	}
	AtomsChanged(true, true);	//update all the windows
}

void MolDisplayWin::OnToggleTool(wxCommandEvent& event) {

	// The tool is toggled automatically by wx, but we don't really want to
	// allow it to be toggled off.  So, we explicitly force any click on the
	// button to be a toggle on.
	toolbar->ToggleTool(event.GetId(), true);
	mAltModifyingToolBar = false;

	switch (event.GetId()) {
		case MMP_TOOL_ARROW:
			glCanvas->SetCursor(wxCursor(wxCURSOR_ARROW));
			break;
		case MMP_TOOL_LASSO:
			glCanvas->SetCursor(wxCursor(*wxCROSS_CURSOR));
			break;
		case MMP_TOOL_HAND:
			glCanvas->SetCursor(wxCursor(wxCURSOR_HAND));
			break;
		default:
			glCanvas->SetCursor(wxCursor(*wxSTANDARD_CURSOR));
			break;
	}

	AdjustMenus();
	UpdateModelDisplay();

}

bool MolDisplayWin::InViewMode(void) {
	return !toolbar || toolbar->GetToolState(MMP_TOOL_ARROW);
}

bool MolDisplayWin::InSelectionMode(void) {
	return toolbar && toolbar->GetToolState(MMP_TOOL_LASSO);
}

bool MolDisplayWin::InEditMode(void) {
	return toolbar && toolbar->GetToolState(MMP_TOOL_HAND);
}

bool MolDisplayWin::InSymmetryEditMode(void) {
	return edit_symmetrically;
}

void MolDisplayWin::LassoStart(const int x, const int y) {
	lasso_start.x = x;
	lasso_start.y = y;
	lasso_end.x = x;
	lasso_end.y = y;
	lasso_has_area = false;
}

void MolDisplayWin::LassoGrown(const int x, const int y) {
	lasso_end.x = x;
	lasso_end.y = y;
	lasso_has_area = true;
}

void MolDisplayWin::LassoEnd(void) {
	lasso_has_area = false;
}

bool MolDisplayWin::LassoHasArea(void) {
	return lasso_has_area;
	// return abs(lasso_end.x - lasso_start.x) > 3 && 
		   // abs(lasso_end.y - lasso_start.y) > 3; 
}

bool MolDisplayWin::LassoContains(const int x, const int y) {
	return ((x >= lasso_start.x && x <= lasso_end.x) ||
	        (x <= lasso_start.x && x >= lasso_end.x)) &&
	       ((y >= lasso_start.y && y <= lasso_end.y) ||
	        (y <= lasso_start.y && y >= lasso_end.y));
}

void UndoData::AddSnapshot(UndoSnapShot * s) {
	while (position < operationCount) {
		//If we are not at the end of the list delete the remaining items
		UndoSnapShot * t = UndoList.back();
		delete t;
		UndoList.pop_back();
		operationCount --;
	}
	UndoList.push_back(s);
	operationCount++;
	position++;
}

void UndoData::Clear(void) {
	while (UndoList.size() > 0) {
		UndoSnapShot * t = UndoList.back();
		delete t;
		UndoList.pop_back();
	}
	operationCount = 0;
	position = 0;
}

void UndoData::UndoOperation(void) {
	if ((position > 0)&&(position<=static_cast<int>(UndoList.size()))) {
		UndoList[position-1]->Restore();
		position --;
	}
}

void UndoData::RedoOperation(void) {
	if ((position >= 0)&&((position+1)<static_cast<int>(UndoList.size()))) {
		position++;
		UndoList[position]->Restore();
	}
}

FrameSnapShot::FrameSnapShot(MoleculeData * target) {
	targetData = target;
	mTarget = target->GetCurrentFramePtr();
	Atoms = mTarget->GetAtoms();
	Bonds = mTarget->GetBonds();
	SpecialAtoms = mTarget->GetSpecialAtomOffsets();
	FragmentNames = target->GetFragmentNames();
	Fragments = mTarget->GetFrameFragmentation();
	FMOFragmentIds = target->GetFMOFragmentIds();
	if (target->GetInternalCoordinates()) {
		IntCoords = std::make_unique<Internals>(target->GetInternalCoordinates());
	}
}

FrameSnapShot::~FrameSnapShot(void) = default;

void FrameSnapShot::Restore(void) {
	//Ok this makes a gross assumption on the validity of the frame pointer
	if (mTarget) {
		//special atoms and fragments must match the restored atoms
		mTarget->RestoreAtomsAndBonds(Atoms, Bonds, SpecialAtoms, Fragments);

		targetData->SetFragmentNames(FragmentNames);
		targetData->SetFMOFragmentIds(FMOFragmentIds);

		if (IntCoords) {	//restore the internal coordinate definitions
			targetData->SetInternalCoordinates(std::make_unique<Internals>(IntCoords.get()));
		}
	}
}

void MolDisplayWin::CreateFrameSnapShot(void) {
	// Also with the toolbar hidden: the Builder menu and the Coordinates window edit then too
	FrameSnapShot * f = new FrameSnapShot(MainData);
	mUndoBuffer.AddSnapshot(f);
	menuEdit->UpdateUI();
}

void MolDisplayWin::Dirtify(bool is_dirty) {

	Dirty = is_dirty;
	menuFile->UpdateUI(); // force accelerators to adjust

}

void MolDisplayWin::ToggleBuilderPalette(void) {
	// Have to make a top-level window for the miniframe to show the right
	// toolbar under OS X.
	wxGetApp().SetTopWindow(this);

	if (!BuilderTool->IsPaletteVisible()) {
		BuilderTool->ShowPalette(true);
		wxGetApp().AdjustAllMenus();
	} else {
		BuilderTool->ShowPalette(false);
	Dirtify();;
	}
} 
void MolDisplayWin::OnSystemAppearanceChange(wxSysColourChangedEvent& event) {
	glCanvas->SetCurrent();
	DoPrefDependent();

	event.Skip();
}

BEGIN_EVENT_TABLE(MolDisplayWin, wxFrame)
	EVT_MENU (MMP_NEWFRAME,         MolDisplayWin::menuFileAppendNewFrame)
#ifndef __WXMAC__
	EVT_MENU (wxID_OPEN,            MolDisplayWin::menuFileOpen)
#endif
	EVT_MENU (MMP_ADDFRAMES,        MolDisplayWin::menuFileAddFramesFromFile)
	EVT_MENU (wxID_SAVE,            MolDisplayWin::menuFileSave)
	EVT_UPDATE_UI(wxID_SAVE,		MolDisplayWin::OnSaveUpdate)
	EVT_MENU (wxID_SAVEAS,          MolDisplayWin::menuFileSave_as)
	EVT_MENU (wxID_CLOSE,           MolDisplayWin::menuFileClose)
	EVT_CLOSE(                      MolDisplayWin::FileClose)
	EVT_MENU (MMP_DELETEFRAME,      MolDisplayWin::menuFileDeleteFrame)
	EVT_MENU (MMP_IMPORTMENU,       MolDisplayWin::menuFileImport)
	EVT_MENU (MMP_EXPORT,           MolDisplayWin::menuFileExport)
	EVT_MENU(MMP_EXPORT_PUBLICATION, MolDisplayWin::menuFileExportPublication)
	EVT_MENU (wxID_PRINT_SETUP,     MolDisplayWin::menuFilePage_setup)
	EVT_MENU (MMP_PRINTOPTIONS,     MolDisplayWin::menuFilePrintOptions)
	EVT_MENU (wxID_PREVIEW,         MolDisplayWin::menuFilePrint_preview)
	EVT_MENU (wxID_PRINT,           MolDisplayWin::menuFilePrint)

	EVT_MENU (wxID_UNDO,            MolDisplayWin::menuEditUndo)
	EVT_MENU (wxID_REDO,            MolDisplayWin::menuEditRedo)
	EVT_UPDATE_UI(wxID_UNDO,		MolDisplayWin::OnUndoUpdate)
	EVT_UPDATE_UI(wxID_REDO,		MolDisplayWin::OnRedoUpdate)
	EVT_MENU (wxID_CUT,             MolDisplayWin::menuEditCut)
	EVT_MENU (wxID_COPY,            MolDisplayWin::menuEditCopy)
	EVT_MENU(MMP_COPYCOORDS, MolDisplayWin::menuEditCopyCoordinates)
	EVT_MENU(MMP_COPYIMAGE, MolDisplayWin::menuEditCopyImage)
	EVT_MENU (wxID_PASTE,           MolDisplayWin::menuEditPaste)
	EVT_UPDATE_UI(wxID_PASTE,       MolDisplayWin::OnPasteUpdate)
	EVT_MENU (wxID_CLEAR,           MolDisplayWin::menuEditClear)
	EVT_UPDATE_UI(wxID_CLEAR,       MolDisplayWin::OnDeleteUpdate)
	EVT_MENU (MMP_SELECT_ALL,       MolDisplayWin::menuEditSelectAll)
	EVT_MENU (MMP_SELECT_NONE,		MolDisplayWin::menuEditSelectNone)
	EVT_UPDATE_UI(MMP_SELECT_NONE,	MolDisplayWin::OnSelectNoneUpdate)
	EVT_UPDATE_UI(MMP_SELECT_ALL,	MolDisplayWin::OnSelectAllUpdate)

	EVT_MENU (MMP_SHOW_FULLSCREEN,  MolDisplayWin::menuViewShowFullScreen)
	EVT_UPDATE_UI(MMP_SHOW_FULLSCREEN, MolDisplayWin::OnShowNormalScreen)
	EVT_MENU (MMP_SHOWMODE,         MolDisplayWin::menuViewShowNormalMode)
	EVT_MENU (MMP_ANIMATEMODE,      MolDisplayWin::menuViewAnimateMode)
	EVT_MENU (MMP_OFFSETMODE,       MolDisplayWin::menuViewOffsetAlongMode)
	EVT_MENU (MMP_PREVMODE,         MolDisplayWin::menuViewPrevNormalMode)
	EVT_MENU (MMP_NEXTMODE,         MolDisplayWin::menuViewNextNormalMode)
	EVT_UPDATE_UI(MMP_SHOWGRADIENT, MolDisplayWin::OnViewGradientUpdate )
	EVT_MENU (MMP_SHOWGRADIENT,     MolDisplayWin::menuViewShowGradient)
	EVT_MENU (MMP_SHOWAXIS,         MolDisplayWin::menuViewShowAxis)
	EVT_MENU(MMP_COLORFRAGMENTS, MolDisplayWin::menuViewColorFragments)
	EVT_UPDATE_UI(MMP_COLORFRAGMENTS, MolDisplayWin::OnColorFragmentsUpdate)
	EVT_MENU (MMP_SHOWSYMMETRYOPERATOR, MolDisplayWin::menuViewShowSymmetryOperators)
	EVT_UPDATE_UI(MMP_SHOWSYMMETRYOPERATOR, MolDisplayWin::OnShowSymOpsUpdate )
	EVT_MENU (MMP_NO_ATOMLABEL,		MolDisplayWin::menuViewHideAtomLabels)
	EVT_MENU (MMP_SHOWATOMLABELS,   MolDisplayWin::menuViewShowAtomLabel)
	EVT_MENU (MMP_SHOWATOMNUMBER,   MolDisplayWin::menuViewShowAtomNumber)
	EVT_MENU (MMP_BOTHATOMLABELS,   MolDisplayWin::menuViewShowBothAtomLabels)
	EVT_MENU (MMP_ADDMARKANNOTATION,   MolDisplayWin::menuViewAddMarkAnnotation)
	EVT_MENU (MMP_ADDLENGTHANNOTATION,   MolDisplayWin::menuViewAddAnnotation)
	EVT_MENU (MMP_ADDANGLEANNOTATION,   MolDisplayWin::menuViewAddAnnotation)
	EVT_MENU (MMP_ADDDIHEDRALANNOTATION,   MolDisplayWin::menuViewAddAnnotation)
	EVT_UPDATE_UI(MMP_ADDMARKANNOTATION, MolDisplayWin::OnAnnotationMarkUpdate )
	EVT_UPDATE_UI(MMP_ADDLENGTHANNOTATION, MolDisplayWin::OnAnnotationLengthUpdate )
	EVT_UPDATE_UI(MMP_ADDANGLEANNOTATION, MolDisplayWin::OnAnnotationAngleUpdate )
	EVT_UPDATE_UI(MMP_ADDDIHEDRALANNOTATION, MolDisplayWin::OnAnnotationDihedralUpdate )
	EVT_MENU (MMP_DELETEALLANNOTATIONS,   MolDisplayWin::menuViewDeleteAllAnnotations)
	EVT_UPDATE_UI(MMP_DELETEALLANNOTATIONS, MolDisplayWin::OnDeleteAnnotationsUpdate )
	EVT_MENU (MMP_WIREFRAMEMODE,	MolDisplayWin::menuViewWireFrameStyle)
	EVT_MENU (MMP_BALLANDSTICKMODE,	MolDisplayWin::menuViewBallAndStickStyle)
	EVT_MENU (MMP_EFP_WIREFRAME,	MolDisplayWin::menuViewEFP_Wireframe)
	EVT_UPDATE_UI(MMP_EFP_WIREFRAME,	MolDisplayWin::OnEFPWireFrameUpdate )
	EVT_MENU (MMP_SHOWPATTERN,		MolDisplayWin::menuViewShow2DPattern)
	EVT_UPDATE_UI(MMP_SHOWPATTERN,	MolDisplayWin::OnShowPatternUpdate )
	EVT_MENU (MMP_ANIMATEFRAMES,    MolDisplayWin::menuViewAnimateFrames)
	EVT_MENU (MMP_TOGGLEABINITIO,	MolDisplayWin::menuViewToggleAIAtomsVis)
	EVT_MENU (MMP_TOGGLEMMATOMS,	MolDisplayWin::menuViewToggleMMAtomsVis)
	EVT_MENU (MMP_TOGGLEEFPATOMS,	MolDisplayWin::menuViewToggleEFPAtomsVis)
	EVT_MENU (MMP_SHRINK10,         MolDisplayWin::menuViewShrink_10)
	EVT_MENU (MMP_ENLARGE10,        MolDisplayWin::menuViewEnlarge_10)
	EVT_MENU (MMP_CENTER,           MolDisplayWin::menuViewCenter)
	EVT_MENU (MMP_AUTOROTATE,       MolDisplayWin::menuViewToggleAutoRotation)
	EVT_UPDATE_UI (MMP_AUTOROTATE,   MolDisplayWin::OnAutoRotationUpdate)
	EVT_MENU (MMP_ROTATETOXAXIS,    MolDisplayWin::menuViewRotateTo_X_axis)
	EVT_MENU (MMP_ROTATETOYAXIS,    MolDisplayWin::menuViewRotateTo_Y_axis)
	EVT_MENU (MMP_ROTATETOZAXIS,    MolDisplayWin::menuViewRotateTo_Z_axis)
	EVT_MENU (MMP_ROTATE180HOR,     MolDisplayWin::menuViewRotate180_horizontal)
	EVT_MENU (MMP_ROTATE180VER,     MolDisplayWin::menuViewRotate180_vertical)
	EVT_MENU (MMP_ROTATEPRINC,      MolDisplayWin::menuViewRotatePrinciple_orientation)
	EVT_MENU (MMP_ROTATEOTHER,      MolDisplayWin::menuViewRotateOther)
	EVT_MENU (MMP_WINDOWPARAMETERS,	MolDisplayWin::menuViewSetWindowParameters)

	EVT_MENU (MMP_SETBONDLENGTH,      MolDisplayWin::menuMoleculeSetBondLength)
	EVT_MENU (MMP_ENERGYEDIT,         MolDisplayWin::menuMoleculeSetFrameEnergy)
	EVT_UPDATE_UI(MMP_CREATELLMPATH,  MolDisplayWin::OnMoleculeCreateLLMPathUpdate )
	EVT_MENU (MMP_CREATELLMPATH,      MolDisplayWin::menuMoleculeCreateLLMPath)
	EVT_MENU (MMP_MINFRAMEMOVEMENTS,  MolDisplayWin::menuMoleculeMinimizeFrameMovements)
	EVT_UPDATE_UI(MMP_CURPOINTGROUP,	MolDisplayWin::OnShowPointGroupUpdate )
	EVT_MENU (MMP_PGC1,					MolDisplayWin::menuSetPointGroup)
	EVT_MENU (MMP_PGCS,					MolDisplayWin::menuSetPointGroup)
	EVT_MENU (MMP_PGCI,					MolDisplayWin::menuSetPointGroup)
	EVT_MENU (MMP_PGCNH,				MolDisplayWin::menuSetPointGroup)
	EVT_MENU (MMP_PGCNV,				MolDisplayWin::menuSetPointGroup)
	EVT_MENU (MMP_PGCN,					MolDisplayWin::menuSetPointGroup)
	EVT_MENU (MMP_PGS2N,				MolDisplayWin::menuSetPointGroup)
	EVT_MENU (MMP_PGDND,				MolDisplayWin::menuSetPointGroup)
	EVT_MENU (MMP_PGDNH,				MolDisplayWin::menuSetPointGroup)
	EVT_MENU (MMP_PGDN,					MolDisplayWin::menuSetPointGroup)
	EVT_MENU (MMP_PGTD,					MolDisplayWin::menuSetPointGroup)
	EVT_MENU (MMP_PGTH,					MolDisplayWin::menuSetPointGroup)
	EVT_MENU (MMP_PGT,					MolDisplayWin::menuSetPointGroup)
	EVT_MENU (MMP_PGOH,					MolDisplayWin::menuSetPointGroup)
	EVT_MENU (MMP_PGO,					MolDisplayWin::menuSetPointGroup)
	EVT_MENU (MMP_PGORDER2,				MolDisplayWin::menuSetPointGroupOrder)
	EVT_MENU (MMP_PGORDER3,				MolDisplayWin::menuSetPointGroupOrder)
	EVT_MENU (MMP_PGORDER4,				MolDisplayWin::menuSetPointGroupOrder)
	EVT_MENU (MMP_PGORDER5,				MolDisplayWin::menuSetPointGroupOrder)
	EVT_MENU (MMP_PGORDER6,				MolDisplayWin::menuSetPointGroupOrder)
	EVT_MENU (MMP_PGORDER7,				MolDisplayWin::menuSetPointGroupOrder)
	EVT_MENU (MMP_PGORDER8,				MolDisplayWin::menuSetPointGroupOrder)
	EVT_MENU (MMP_DETERMINEPG,			MolDisplayWin::menuMoleculeDetermineSym)
	EVT_MENU (MMP_SYMADAPTCOORDS,		MolDisplayWin::menuMoleculeSymCoords)
	EVT_MENU (MMP_CONVERTTOBOHR,		MolDisplayWin::menuMoleculeConvertToBohr)
	EVT_MENU (MMP_CONVERTTOANGSTROMS,	MolDisplayWin::menuMoleculeConvertToAngstroms)
	EVT_MENU (MMP_INVERTNORMALMODE,		MolDisplayWin::menuMoleculeInvertNormalMode)
	EVT_MENU (MMP_SHOW_TOOLBAR,			MolDisplayWin::menuBuilderShowToolbar)
	EVT_UPDATE_UI(MMP_SHOW_TOOLBAR,		MolDisplayWin::OnShowToolbarUpdate)
	EVT_UPDATE_UI(MMP_SHOWBUILDTOOLS,	MolDisplayWin::OnShowBuildToolsUpdate)
	EVT_MENU (MMP_SHOWBUILDTOOLS,		MolDisplayWin::menuBuilderShowBuildTools)
	EVT_MENU (MMP_ADDHYDROGENS,			MolDisplayWin::menuBuilderAddHydrogens)
	EVT_MENU (MMP_DELETEHYDROGENS,		MolDisplayWin::menuBuilderDeleteHydrogens)
	EVT_MENU(MMP_CLEANUPGEOMETRY, MolDisplayWin::menuBuilderCleanUpGeometry)
	EVT_MENU (MMP_SHOWBONDSITES,		MolDisplayWin::menuBuilderShowBondSites)
	EVT_MENU (MMP_SYMMETRY_EDIT,		MolDisplayWin::menuBuilderSymmetryEdit)
	/* EVT_MENU (MMP_SYMMETRY_REGEN,		MolDisplayWin::menuBuilderRegenSymmetry) */
	EVT_MENU (MMP_SAVESTRUCTURE,		MolDisplayWin::menuBuilderSaveStructure)
	EVT_UPDATE_UI(MMP_ADDHYDROGENS,		MolDisplayWin::OnAddHydrogensUpdate)
	EVT_UPDATE_UI(MMP_CLEANUPGEOMETRY, MolDisplayWin::OnCleanUpGeometryUpdate)
	EVT_UPDATE_UI(MMP_SAVESTRUCTURE,	MolDisplayWin::OnSaveStructureUpdate)
	EVT_UPDATE_UI(MMP_SHOWBONDSITES,	MolDisplayWin::OnShowBondSitesUpdate)
	EVT_UPDATE_UI(MMP_SYMMETRY_EDIT,	MolDisplayWin::OnShowSymmetryEdit)
	EVT_UPDATE_UI_RANGE(MMP_NEWFRAME, MMP_ANNOTATIONSSUBMENU,
	                    MolDisplayWin::UpdateAtomsOptions)
	EVT_UPDATE_UI(wxID_COPY,			MolDisplayWin::UpdateAtomsOptions)
	EVT_MENU(MMP_MOLECULEDISPLAYWINDOW, MolDisplayWin::menuWindowMoleculeDisplay)
	EVT_MENU (MMP_BONDSWINDOW,			MolDisplayWin::menuWindowBonds)
	EVT_MENU (MMP_COORDSWINDOW,			MolDisplayWin::menuWindowCoordinates)
	EVT_MENU (MMP_ENERGYPLOTWINDOW,		MolDisplayWin::menuWindowEnergy_plot)
	EVT_MENU (MMP_FREQUENCIESWINDOW,	MolDisplayWin::menuWindowFrequencies)
	EVT_MENU(MMP_SPECTRAWINDOW, MolDisplayWin::menuWindowSpectra)
	EVT_UPDATE_UI(MMP_SPECTRAWINDOW, MolDisplayWin::OnSpectraWindowUpdate)
	EVT_MENU(MMP_FRAGMENTSWINDOW, MolDisplayWin::menuWindowFragments)
	EVT_UPDATE_UI(MMP_FRAGMENTSWINDOW, MolDisplayWin::OnFragmentsWindowUpdate)
	EVT_MENU(MMP_ORBITALSWINDOW, MolDisplayWin::menuWindowOrbitals)
	EVT_UPDATE_UI(MMP_ORBITALSWINDOW, MolDisplayWin::OnOrbitalsWindowUpdate)
	EVT_MENU(MMP_INPUTBUILDERWINDOW, MolDisplayWin::menuWindowInput_builder)
	EVT_MENU (MMP_SURFACESWINDOW,		MolDisplayWin::menuWindowSurfaces)
	EVT_MENU (MMP_LOCAL_PREFERENCES,		MolDisplayWin::menuPreferences)
	EVT_MENU(MMP_ZMATRIXWINDOW, MolDisplayWin::menuWindowZMatrix)
	EVT_MENU(MMP_TRANSITIONSTATEWINDOW, MolDisplayWin::menuWindowTransitionState)
	EVT_MENU(MMP_CONFIRMTRANSITIONWINDOW, MolDisplayWin::menuWindowConfirmTransition)
	EVT_MENU (MMP_ZMATRIXCALC,			MolDisplayWin::menuWindowZMatrixCalc)

	EVT_TIMER(MMP_ANIMATEFRAMESTIMER, MolDisplayWin::OnFrameAnimationTimer)
	EVT_TIMER(MMP_ANIMATEMODETIMER, MolDisplayWin::OnModeAnimation)
	EVT_TIMER(MMP_STATUS_TIMER, MolDisplayWin::OnStatusTimer)
	EVT_TIMER(MMP_ROTATE_TIMER, MolDisplayWin::OnRotateTimer)
	EVT_SIZE(MolDisplayWin::eventSize)
	EVT_KEY_DOWN (MolDisplayWin::KeyHandler)
	EVT_KEY_UP (MolDisplayWin::KeyUpHandler)
//	EVT_MENU_OPEN(MolDisplayWin::OnMenuOpen)
	EVT_KILL_FOCUS(MolDisplayWin::OnKillFocus)
	EVT_ACTIVATE(MolDisplayWin::OnActivate)
	EVT_TOOL_RANGE(MMP_TOOL_ARROW, MMP_TOOL_HAND, MolDisplayWin::OnToggleTool)
	EVT_SYS_COLOUR_CHANGED(MolDisplayWin::OnSystemAppearanceChange)
END_EVENT_TABLE()


/* ------------------------------------------------------------------------- */

/**
 * Drops the scene and the renderer's copies of what came from it (uploaded
 * meshes, sorted transparent triangles). It should be called when surfaces
 * are updated or the model changed in a way that alters them. It does not
 * rebuild anything: the next draw does.
 */
void MolDisplayWin::ReleaseLists() {
	InvalidateScene();
	if (glCanvas) glCanvas->ReleaseRenderResources();
}

SceneDisplayState MolDisplayWin::FragmentDisplayState() const {
	SceneDisplayState state;
	state.colorByFragment = mColorByFragment;
	state.pickedFragments = mPickedFragments;
	return state;
}

void MolDisplayWin::SetFragmentView(bool colorByFragment, const std::vector<long> & picked) {
	mColorByFragment = colorByFragment;
	mPickedFragments = picked;
}

void MolDisplayWin::ShowAtomHalos(const std::vector<long> & atoms) {
	if (atoms == mHaloAtoms) return;
	mHaloAtoms = atoms;
	if (glCanvas) glCanvas->Refresh(false);
}

void MolDisplayWin::ShowReferenceAtoms(const std::vector<long> & atoms,
									   const std::vector<SceneColor> & colors) {
	if (atoms == mReferenceAtoms && colors == mReferenceColors) return;
	mReferenceAtoms = atoms;
	mReferenceColors = colors;
	if (glCanvas) glCanvas->Refresh(false);
}

const Scene & MolDisplayWin::CurrentScene() {
	SceneDisplayState displayState;
	displayState.highlightSelection = mHighliteState;
	displayState.symmetryEdit = InSymmetryEditMode();
	displayState.showBondSites = InEditMode() && show_bond_sites;
	displayState.colorByFragment = mColorByFragment;
	displayState.pickedFragments = mPickedFragments;
	displayState.haloAtoms = mReferenceAtoms;
	displayState.haloAtoms.insert(displayState.haloAtoms.end(), mHaloAtoms.begin(),
								  mHaloAtoms.end());
	displayState.haloColors = mReferenceColors;
	// The display state lives in the window, not the model: a change in it
	// makes the scene stale even when nothing asked for a rebuild.
	if (sceneValid_ && (scene_.highlightSelection != displayState.highlightSelection ||
						scene_.symmetryEdit != displayState.symmetryEdit ||
						scene_.showBondSites != displayState.showBondSites ||
						scene_.colorByFragment != displayState.colorByFragment ||
						scene_.pickedFragments != displayState.pickedFragments ||
						scene_.haloAtoms != displayState.haloAtoms ||
						scene_.haloColors != displayState.haloColors)) {
		sceneValid_ = false;
	}
	if (!sceneValid_) {
		MainData->UpdateSurfacesForDisplay();	// the scene builder only reads the model
		static const bool log_builds = getenv("MMP_SCENE_LOG") != NULL;
		const std::chrono::steady_clock::time_point started = std::chrono::steady_clock::now();
		// The previous scene lets the builder keep surface meshes that did not change.
		scene_ = SceneBuilder::BuildForDisplay(*MainData, *Prefs, displayState, &scene_);
		sceneValid_ = true;
		++sceneGeneration_;
		if (log_builds) {
			const double milliseconds = std::chrono::duration<double, std::milli>(
				std::chrono::steady_clock::now() - started).count();
			size_t meshTriangles = 0;
			for (const SceneSurface & surface : scene_.surfaces) {
				if (const SceneSurface3D * volume = std::get_if<SceneSurface3D>(&surface))
					meshTriangles += volume->mesh.indices.size() / 3;
			}
			fprintf(stderr, "scene: rebuilt, generation %llu, build %.3f ms, %zu mesh triangles\n",
					(unsigned long long) sceneGeneration_, milliseconds, meshTriangles);
		}
	}
	return scene_;
}

/**
 * Hands the renderer what depends on the preferences: tessellation, shaders,
 * lighting and the background. It should be called when the preferences or
 * the system's appearance change. It needs the canvas' GL context to be
 * current, so it must not run in a parent's constructor.
 */
void MolDisplayWin::DoPrefDependent() {
	RenderSettings settings;
	settings.atomQuality = Prefs->GetQD3DAtomQuality();
	settings.shaderMode = Prefs->GetShaderMode();
	settings.fillBrightness = Prefs->GetQD3DFillBrightness();
	settings.pointBrightness = Prefs->GetQD3DPointBrightness();

	// The background is the user's preference.
	RGBColor *BackgroundColor = Prefs->GetBackgroundColorLoc();
	float red, green, blue;
	red = (float) BackgroundColor->red / 65536;
	green = (float) BackgroundColor->green / 65536;
	blue = (float) BackgroundColor->blue / 65536;
	//Handle dark mode by inverting the black/white of the graph, if needed.
	//Rendered reference images must not depend on the system appearance.
	wxSystemAppearance appearance = wxSystemSettings::GetAppearance();
	if (!gRenderImageMode && appearance.IsDark() &&
		(red > 0.99) && (green > 0.99) && (blue > 0.99)) {
		red = green = blue = 0.0;
	}
	settings.background = SceneColor{red, green, blue, 1.0f};

	settings.shaderDirectory =
		std::string(wxStandardPaths::Get().GetResourcesDir().ToAscii());
	glCanvas->ConfigureRenderer(settings);
}
