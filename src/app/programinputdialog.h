/*
 * The metalquicha and terco page of the Input Builder window
 * (inputbuilderframe.h): the options of a calculation, a live preview of the
 * input files for the current frame and what CheckProgramInput says about them.
 * Which options are shown follows from the program, the calculation and the
 * method; only shown options reach the files. It can also run the program on
 * them: where each program's executable is is shared by all windows
 * (programpaths.h); nothing else is saved.
 */

#ifndef PROGRAMINPUTDIALOG_H
#define PROGRAMINPUTDIALOG_H

#include "ProgramInput.h"
#include "programpaths.h"
#include "programrunner.h"

#include <wx/timer.h>
#include <wx/wx.h>

#include <chrono>
#include <optional>
#include <string>
#include <vector>

class MolDisplayWin;
class wxNotebook;
class wxScrolledWindow;
class wxSpinCtrl;
class wxStaticBoxSizer;

class ProgramInputDialog : public wxPanel {
public:
	/// host shows the panel and, like molecule, must outlive it.
	ProgramInputDialog(wxWindow * host, MolDisplayWin * molecule, mmp::InputProgram program);

	/// Changes to the other program, keeping the options.
	void SetProgram(mmp::InputProgram program);
	/// Whether the input can be saved: nothing under Checks stands in the way.
	bool CanSave() const { return !blocked_; }
	/// Asks for a name and writes the input files.
	void SaveInput();
	/// Puts the text of the file on show on the clipboard.
	void CopyPreview() const;

	/// Takes the geometry, charge and multiplicity of the current frame again.
	/// Call after anything that changes the frame or its atoms.
	void FrameChanged();
	/// Chooses the optimization to a transition state, and the frequencies after it if the
	/// program does both in one run.
	void SetUpSaddleSearch();
	/// Chooses the frequencies of the structure as it is.
	void SetUpFrequencies();
	/// Call when the molecule's file name changes: the input files are named
	/// after it, and terco's .toml names its .xyz.
	void FileNameChanged();
	/**
	 * To call before the window is closed. With a program running it asks, when
	 * canVeto, whether to stop it: false keeps the window and the run, true has
	 * ended the run.
	 */
	bool ConfirmClose(bool canVeto);

private:
	/// Which of the options that do not always apply are shown.
	struct Shown {
		bool functional = false;
		bool basis = false; ///< and the Cartesian functions
		bool densityFitting = false;
		bool scfFittingBasis = false;
		bool correlation = false;
		bool correlationFittingBasis = false;
		bool excitedStates = false;
		bool excitedSpin = false;
		bool excitedTarget = false;
		// Properties; all false: none for this program and method.
		bool polarizability = false;
		bool magneticAndRaman = false;
		bool analyses = false; ///< charges, bond orders, Fukui, bonding
		bool naturalOrbitals = false;
		bool intrinsicOrbitals = false;
		bool bondingAnalysis = false;
		bool relaxedDensity = false;
		bool optimization = false;
		// Of the optimization.
		bool minimizer = false; ///< else the transition state search
		bool hessianUpdate = false;
		bool initialHessian = false;
		bool lineSearch = false;
		bool thermochemistry = false;
		bool symmetryNumber = false;
		bool fragments = false;
	};
	/// The controls read into the library's settings.
	struct Settings {
		mmp::ProgramInput input;
		std::vector<wxString> problems; ///< fields that do not hold a number
	};

	/// Input files that have been written.
	struct SavedInput {
		mmp::InputProgram program;
		wxString directory;
		mmp::RunPlan plan;           ///< to run them; its executable is the one given
		std::vector<wxString> files; ///< the inputs and the run's outputs, full paths
	};
	/// The run that is going on.
	struct Run {
		mmp::InputProgram program = mmp::InputProgram::Metalquicha;
		wxString result;             ///< full path of the file to open
		std::vector<wxString> files; ///< the inputs and outputs, full paths
		std::chrono::steady_clock::time_point started;
	};

	void CreateRunControls(wxWindow * parent, wxSizer * sizer);
	void CreateControls();
	void CreateOptions(wxWindow * parent, wxSizer * sizer);
	void CreateProperties(wxWindow * parent, wxSizer * sizer);
	/// Shows the properties that apply, the settings of those that are asked
	/// for, and their number on the tab.
	void ShowPropertyOptions(const Shown & shown);
	void ReadProperties(const Shown & shown, mmp::ProgramInput::Properties & asked) const;
	/// Fills the choices and lists that depend on the program.
	void ShowProgram();
	/// Shows the options that apply, then the preview and the issues.
	void Rebuild();
	void ShowOptions();
	Shown Applicable() const;
	Settings ReadSettings() const;
	void ShowFiles(const std::vector<mmp::InputFile> & files);
	void ShowIssues(const Settings & settings, const std::vector<mmp::InputIssue> & issues);
	/// Asks for a name and writes the input files. With an executable, also
	/// asks about results of an earlier run and removes them.
	std::optional<SavedInput> Save(const wxString & executable = wxString());
	/// Why the program cannot be started now; empty when it can.
	wxString CannotRun() const;
	/// The buttons of the run and why they are off.
	void ShowRunState();
	void ShowElapsed();
	/// The saved executable of the chosen program.
	void ShowExecutable();
	/// A path saved elsewhere.
	void OnPathChanged(mmp::InputProgram program);
	void StartRun();
	void AppendLog(const wxString & text);
	void RunFinished(int status, bool stopped);
	void OpenResult(const wxString & path);
	/// The text of the file on show.
	wxTextCtrl * CurrentPreview() const;

	mmp::InputProgram Program() const;
	mmp::InputTask Task() const;
	mmp::InputMethod Method() const;
	mmp::Minimizer Minimizer() const;
	mmp::HessianUpdate HessianUpdate() const;
	/// The choices of the optimization; the numbers are left at their defaults.
	mmp::ProgramInput::Optimization OptimizerChoices() const;

	void OnChange(wxCommandEvent & event);
	void OnTask(wxCommandEvent & event);
	void OnMethod(wxCommandEvent & event);
	void OnFunctional(wxCommandEvent & event);
	void OnMinimizer(wxCommandEvent & event);
	void OnHessianUpdate(wxCommandEvent & event);
	void OnSave(wxCommandEvent & event);
	void OnCopy(wxCommandEvent & event);
	void OnExecutable(wxCommandEvent & event);
	void OnBrowse(wxCommandEvent & event);
	void OnRun(wxCommandEvent & event);
	void OnStop(wxCommandEvent & event);
	void OnElapsed(wxTimerEvent & event);

	MolDisplayWin * molecule_;
	mmp::InputProgram program_;

	mmp::InputGeometry geometry_;
	/// The molecule's values last put into the spin controls.
	std::optional<long> moleculeCharge_;
	std::optional<long> moleculeMultiplicity_;
	/// What the user picked, kept while another program cannot do it.
	mmp::InputTask wantedTask_ = mmp::InputTask::Energy;
	mmp::InputMethod wantedMethod_ = mmp::InputMethod::HartreeFock;
	wxString wantedFunctional_;
	mmp::Minimizer wantedMinimizer_ = mmp::Minimizer::Lbfgs;
	mmp::HessianUpdate wantedUpdate_ = mmp::HessianUpdate::ProgramDefault;
	std::vector<mmp::InputTask> tasks_;       ///< the entries of taskChoice_
	std::vector<mmp::InputMethod> methods_;   ///< the entries of methodChoice_
	std::vector<mmp::Minimizer> minimizers_;  ///< the entries of minimizerChoice_
	std::vector<mmp::HessianUpdate> updates_; ///< the entries of updateChoice_
	std::vector<std::string> pageTexts_;      ///< the text of each preview page
	bool blocked_ = true;

	wxNotebook * pages_ = nullptr;            ///< of the two pages below
	wxScrolledWindow * options_ = nullptr;    ///< how to compute
	wxScrolledWindow * properties_ = nullptr; ///< what else to report
	wxChoice * taskChoice_ = nullptr;
	wxChoice * methodChoice_ = nullptr;
	wxStaticText * functionalLabel_ = nullptr;
	wxComboBox * functionalCombo_ = nullptr;
	wxStaticText * basisLabel_ = nullptr;
	wxComboBox * basisCombo_ = nullptr;
	wxCheckBox * cartesianCheck_ = nullptr;
	wxSpinCtrl * chargeSpin_ = nullptr;
	wxSpinCtrl * multiplicitySpin_ = nullptr;
	wxTextCtrl * titleText_ = nullptr;

	wxStaticBoxSizer * fragmentsBox_ = nullptr;
	wxCheckBox * fragmentsCheck_ = nullptr;
	wxChoice * expansionChoice_ = nullptr;
	wxSpinCtrl * levelSpin_ = nullptr;

	wxStaticBoxSizer * scfBox_ = nullptr;
	wxCheckBox * densityFittingCheck_ = nullptr;
	wxStaticText * scfFittingLabel_ = nullptr;
	wxComboBox * scfFittingCombo_ = nullptr;
	wxTextCtrl * scfIterationsText_ = nullptr;
	wxTextCtrl * scfToleranceText_ = nullptr;

	wxStaticBoxSizer * correlationBox_ = nullptr;
	wxStaticText * correlationFittingLabel_ = nullptr;
	wxComboBox * correlationFittingCombo_ = nullptr;
	wxCheckBox * frozenCoreCheck_ = nullptr;

	wxChoice * solvationChoice_ = nullptr;
	wxTextCtrl * dielectricText_ = nullptr;

	wxStaticBoxSizer * excitedBox_ = nullptr;
	wxCheckBox * excitedCheck_ = nullptr;
	wxSpinCtrl * excitedCountSpin_ = nullptr;
	wxChoice * excitedMethodChoice_ = nullptr;
	wxStaticText * excitedSpinLabel_ = nullptr;
	wxChoice * excitedSpinChoice_ = nullptr;
	wxStaticText * excitedTargetLabel_ = nullptr;
	wxSpinCtrl * excitedTargetSpin_ = nullptr;

	wxStaticText * noPropertiesText_ = nullptr;
	wxStaticBoxSizer * spectroscopyBox_ = nullptr;
	wxCheckBox * nmrCheck_ = nullptr;
	wxCheckBox * couplingCheck_ = nullptr;
	wxCheckBox * polarizabilityCheck_ = nullptr;
	wxCheckBox * ramanCheck_ = nullptr;

	wxStaticBoxSizer * atomsBox_ = nullptr;
	wxCheckBox * chargesCheck_ = nullptr;
	wxStaticText * chargeSchemeLabel_ = nullptr;
	wxChoice * chargeSchemeChoice_ = nullptr;
	wxCheckBox * bondOrdersCheck_ = nullptr;
	wxStaticText * bondOrderSchemeLabel_ = nullptr;
	wxChoice * bondOrderSchemeChoice_ = nullptr;
	wxCheckBox * fukuiCheck_ = nullptr;
	wxStaticText * fukuiLabel_ = nullptr;
	wxChoice * fukuiChoice_ = nullptr;

	wxStaticBoxSizer * orbitalsBox_ = nullptr;
	wxCheckBox * naturalCheck_ = nullptr;
	wxCheckBox * intrinsicCheck_ = nullptr;
	wxStaticText * localizationLabel_ = nullptr;
	wxChoice * localizationChoice_ = nullptr;
	wxCheckBox * bondingCheck_ = nullptr;
	wxCheckBox * bondingEnergyCheck_ = nullptr;
	wxCheckBox * bondingMoldenCheck_ = nullptr;
	wxCheckBox * bondingCubeCheck_ = nullptr;

	wxStaticBoxSizer * densityBox_ = nullptr;
	wxCheckBox * relaxedCheck_ = nullptr;

	wxStaticBoxSizer * optimizationBox_ = nullptr;
	wxChoice * targetChoice_ = nullptr;
	wxStaticText * minimizerLabel_ = nullptr;
	wxChoice * minimizerChoice_ = nullptr;
	wxStaticText * saddleLabel_ = nullptr;
	wxChoice * saddleChoice_ = nullptr;
	wxChoice * coordinatesChoice_ = nullptr;
	wxStaticText * initialHessianLabel_ = nullptr;
	wxChoice * initialHessianChoice_ = nullptr;
	wxStaticText * updateLabel_ = nullptr;
	wxChoice * updateChoice_ = nullptr;
	wxStaticText * lineSearchLabel_ = nullptr;
	wxChoice * lineSearchChoice_ = nullptr;
	wxTextCtrl * stepsText_ = nullptr;
	wxTextCtrl * gradientText_ = nullptr;

	wxStaticBoxSizer * thermoBox_ = nullptr; ///< and the Hessian
	wxChoice * hessianChoice_ = nullptr;
	wxTextCtrl * temperatureText_ = nullptr;
	wxTextCtrl * pressureText_ = nullptr;
	wxStaticText * symmetryLabel_ = nullptr;
	wxSpinCtrl * symmetrySpin_ = nullptr;

	wxNotebook * preview_ = nullptr;
	wxTextCtrl * issuesText_ = nullptr;
	wxButton * saveButton_ = nullptr;
	wxButton * copyButton_ = nullptr;

	wxStaticText * executableLabel_ = nullptr;
	wxTextCtrl * executableText_ = nullptr;
	wxButton * runButton_ = nullptr;
	wxButton * stopButton_ = nullptr;
	wxCheckBox * openCheck_ = nullptr;
	wxStaticText * statusText_ = nullptr;
	wxStaticText * reasonText_ = nullptr;
	wxTextCtrl * logText_ = nullptr;

	Run run_;
	bool asking_ = false;   ///< ConfirmClose's question is on screen
	wxString resultToOpen_; ///< of a run that ended while it was
	wxTimer elapsedTimer_;
	ProgramPathWatch pathWatch_;
	/// Last, so that it goes first: its callbacks use the members above.
	ProgramRunner runner_;
};

#endif
