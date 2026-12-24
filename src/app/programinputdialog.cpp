#include "Globals.h"
#include "mmp_gl.h"

#include "wx/wxprec.h"

#include "wx/wx.h"

#include "Frame.h"
#include "Log.h"
#include "Messages.h"
#include "MolDisplayWin.h"
#include "WxCoreConvert.h"
#include "main.h"
#include "programinputdialog.h"

#include <wx/clipbrd.h>
#include <wx/config.h>
#include <wx/file.h>
#include <wx/filename.h>
#include <wx/notebook.h>
#include <wx/scrolwin.h>
#include <wx/spinctrl.h>

#include <algorithm>
#include <cmath>
#include <memory>

using mmp::InputMethod;
using mmp::InputProgram;
using mmp::InputTask;

namespace {

const InputTask kTasks[] = {InputTask::Energy, InputTask::Gradient, InputTask::Optimize,
							InputTask::Frequencies, InputTask::OptimizeAndFrequencies};
const InputMethod kMethods[] = {
	InputMethod::HartreeFock, InputMethod::Dft,    InputMethod::Mp2,   InputMethod::RiMp2,
	InputMethod::Ccsd,        InputMethod::RiCcsd, InputMethod::CcsdT, InputMethod::RiCcsdT,
	InputMethod::Gfn1Xtb,     InputMethod::Gfn2Xtb};
const long kMostCharge = 999;
const long kMostCount = 999;
/// The log drops its first half when it grows longer than this.
const long kMostLog = 2 * 1000 * 1000;

/// Where the executable of a program is remembered.
wxString ExecutableKey(InputProgram program) {
	return program == InputProgram::Terco ? wxT("/Programs/terco") : wxT("/Programs/metalquicha");
}

wxString ProgramName(InputProgram program) {
	return program == InputProgram::Terco ? wxT("terco") : wxT("metalquicha");
}

wxString Duration(std::chrono::steady_clock::duration elapsed) {
	const long long seconds = std::chrono::duration_cast<std::chrono::seconds>(elapsed).count();
	if (seconds < 3600) return wxString::Format(wxT("%lld:%02lld"), seconds / 60, seconds % 60);
	return wxString::Format(wxT("%lld:%02lld:%02lld"), seconds / 3600, seconds / 60 % 60,
							seconds % 60);
}

wxString TaskName(InputTask task) {
	switch (task) {
		case InputTask::Energy:
			return _("Energy");
		case InputTask::Gradient:
			return _("Gradient");
		case InputTask::Optimize:
			return _("Geometry optimization");
		case InputTask::Frequencies:
			return _("Frequencies");
		case InputTask::OptimizeAndFrequencies:
			return _("Optimization and frequencies");
	}
	return wxString();
}

wxString MethodName(InputMethod method) {
	switch (method) {
		case InputMethod::HartreeFock:
			return _("Hartree-Fock");
		case InputMethod::Dft:
			return _("DFT");
		case InputMethod::Mp2:
			return wxT("MP2");
		case InputMethod::RiMp2:
			return wxT("RI-MP2");
		case InputMethod::Ccsd:
			return wxT("CCSD");
		case InputMethod::RiCcsd:
			return wxT("RI-CCSD");
		case InputMethod::CcsdT:
			return wxT("CCSD(T)");
		case InputMethod::RiCcsdT:
			return wxT("RI-CCSD(T)");
		case InputMethod::Gfn1Xtb:
			return wxT("GFN1-xTB");
		case InputMethod::Gfn2Xtb:
			return wxT("GFN2-xTB");
	}
	return wxString();
}

/// The method to show for one the program does not have.
InputMethod Substitute(InputProgram program, InputMethod method) {
	if (mmp::Offers(program, method)) return method;
	switch (method) {
		case InputMethod::Mp2:
			return InputMethod::RiMp2;
		case InputMethod::Ccsd:
			return InputMethod::RiCcsd;
		case InputMethod::CcsdT:
			return InputMethod::RiCcsdT;
		default:
			return InputMethod::Dft;
	}
}

bool IsXtb(InputMethod method) {
	return method == InputMethod::Gfn1Xtb || method == InputMethod::Gfn2Xtb;
}

bool IsRi(InputMethod method) {
	return method == InputMethod::RiMp2 || method == InputMethod::RiCcsd ||
		   method == InputMethod::RiCcsdT;
}

/// A functional name without case, '-' and '_'.
wxString Bare(wxString name) {
	name.MakeLower();
	name.Replace(wxT("-"), wxEmptyString);
	name.Replace(wxT("_"), wxEmptyString);
	return name;
}

/// The wanted functional as the program spells it; b3lyp for one that only the
/// other program lists; a name neither lists stays as typed.
wxString FunctionalFor(InputProgram program, const wxString & wanted) {
	for (const std::string & name : mmp::OfferedFunctionals(program))
		if (wanted.IsSameAs(wxString::FromUTF8(name.c_str()), false)) return wanted;
	for (const std::string & name : mmp::OfferedFunctionals(program))
		if (Bare(wanted) == Bare(wxString::FromUTF8(name.c_str())))
			return wxString::FromUTF8(name.c_str());
	const InputProgram other =
		program == InputProgram::Terco ? InputProgram::Metalquicha : InputProgram::Terco;
	for (const std::string & name : mmp::OfferedFunctionals(other))
		if (Bare(wanted) == Bare(wxString::FromUTF8(name.c_str()))) return wxT("b3lyp");
	return wanted;
}

wxArrayString Strings(const std::vector<std::string> & names) {
	wxArrayString strings;
	for (const std::string & name : names) strings.Add(wxString::FromUTF8(name.c_str()));
	return strings;
}

/// New entries for a combo box; its text stays.
void SetEntries(wxComboBox * combo, const std::vector<std::string> & names) {
	const wxEventBlocker blocker(combo); // Set() reports an emptied text
	const wxString value = combo->GetValue();
	combo->Set(Strings(names));
	combo->ChangeValue(value);
}

wxString Trimmed(wxString text) {
	text.Trim(true).Trim(false);
	return text;
}

/// The number in a text, in the user's or the C locale.
std::optional<double> Real(const wxString & text) {
	double value = 0.0;
	if (!text.ToDouble(&value) && !text.ToCDouble(&value)) return std::nullopt;
	if (!std::isfinite(value)) return std::nullopt;
	return value;
}

std::optional<long> Whole(const wxString & text) {
	long value = 0;
	if (!text.ToLong(&value) && !text.ToCLong(&value)) return std::nullopt;
	return value;
}

/// The name of a file without directory and extension, as a stem that needs no
/// quoting; "input" for a molecule without a file.
wxString StemFromPath(const wxString & path) {
	wxString stem = wxFileName(path).GetName();
	for (std::size_t i = 0; i < stem.length(); i++) {
		const wxUniChar c = stem[i];
		if ((c.IsAscii() && c.GetValue() <= 0x20) || wxString(wxT("/\\:*?\"<>|")).Find(c) >= 0)
			stem[i] = '_';
	}
	while (stem.StartsWith(wxT("."))) stem.erase(0, 1);
	return stem.empty() ? wxString(wxT("input")) : stem;
}

/// The stem of a file name the user typed: an input file's extension is
/// stripped, any other dot belongs to the name.
wxString StemOfChoice(const wxString & path) {
	const wxFileName name(path);
	const wxString extension = name.GetExt().Lower();
	if (extension == wxT("json") || extension == wxT("toml") || extension == wxT("xyz"))
		return name.GetName();
	return name.GetFullName();
}

/// Writes all the files or, when one cannot be written, none of them.
bool WriteFiles(const std::vector<mmp::InputFile> & files, const wxString & directory) {
	const wxLogNull quiet; // the failure is reported by the caller
	std::vector<std::unique_ptr<wxTempFile>> written;
	for (const mmp::InputFile & file : files) {
		const wxFileName path(directory, wxString::FromUTF8(file.name.c_str()));
		auto out = std::make_unique<wxTempFile>(path.GetFullPath());
		if (!out->IsOpened() || !out->Write(file.text.data(), file.text.size()) || !out->Flush())
			return false; // the temporary files are discarded
		written.push_back(std::move(out));
	}
	return std::all_of(written.begin(), written.end(),
					   [](const auto & out) { return out->Commit(); });
}

/// Scrolls the panel by a wheel event that one of its controls received.
/// wxGTK leaves the panel's scrolling to GTK, so passing the event on does nothing.
void ScrollByWheel(wxScrolledWindow * panel, const wxMouseEvent & event, int & rotation) {
	if (event.GetWheelAxis() != wxMOUSE_WHEEL_VERTICAL || event.GetWheelDelta() <= 0) return;
	rotation += event.GetWheelRotation(); // touchpads send fractions of a notch
	const int notches = rotation / event.GetWheelDelta();
	rotation -= notches * event.GetWheelDelta();
	int top = 0;
	panel->GetViewStart(nullptr, &top);
	if (notches)
		panel->Scroll(-1, std::max(0, top - notches * std::max(1, event.GetLinesPerAction())));
}

/// The wheel over a control that would change its value scrolls the panel
/// instead, for every such control below parent.
void ScrollInsteadOfChanging(wxWindow * parent, wxScrolledWindow * panel) {
	for (wxWindow * child : parent->GetChildren()) {
		if (dynamic_cast<wxChoice *>(child) || dynamic_cast<wxComboBox *>(child) ||
			dynamic_cast<wxSpinCtrl *>(child)) {
			// Not skipped, so that the native control does not see the wheel.
			child->Bind(wxEVT_MOUSEWHEEL, [panel, rotation = 0](wxMouseEvent & event) mutable {
				ScrollByWheel(panel, event, rotation);
			});
		}
		ScrollInsteadOfChanging(child, panel);
	}
}

/// A labelled group of two columns: names and controls.
struct Group {
	wxStaticBoxSizer * box;
	wxFlexGridSizer * grid;

	Group(wxWindow * parent, wxSizer * sizer, const wxString & title)
		: box(new wxStaticBoxSizer(wxVERTICAL, parent, title)), grid(new wxFlexGridSizer(2, 4, 8)) {
		grid->AddGrowableCol(1);
		box->Add(grid, 0, wxEXPAND | wxALL, 4);
		sizer->Add(box, 0, wxEXPAND | wxLEFT | wxRIGHT | wxTOP, 6);
	}
	wxWindow * Parent() const { return box->GetStaticBox(); }
	/// A row with a name before the control; returns the name.
	wxStaticText * Row(const wxString & name, wxWindow * control) {
		wxStaticText * label = new wxStaticText(Parent(), wxID_ANY, name);
		grid->Add(label, 0, wxALIGN_CENTER_VERTICAL);
		grid->Add(control, 0, wxEXPAND);
		return label;
	}
	/// A row of a control that names itself.
	void Row(wxCheckBox * check) {
		grid->AddSpacer(0);
		grid->Add(check, 0);
	}
};

} // namespace

ProgramInputDialog::ProgramInputDialog(MolDisplayWin * parent)
	: wxFrame(parent, wxID_ANY, _("Metalquicha and terco Input"), wxDefaultPosition, wxDefaultSize,
			  wxCAPTION | wxRESIZE_BORDER | wxSYSTEM_MENU | wxCLOSE_BOX),
	  parent_(parent), elapsedTimer_(this),
	  runner_([this](const wxString & text) { AppendLog(text); },
			  [this](int status, bool stopped) { RunFinished(status, stopped); }) {
	CreateMenus();
	CreateControls();
	Bind(wxEVT_CLOSE_WINDOW, &ProgramInputDialog::OnCloseWindow, this);
	Bind(wxEVT_TIMER, &ProgramInputDialog::OnElapsed, this, elapsedTimer_.GetId());
	ShowExecutable();
	ShowProgram();
	FrameChanged();
	UpdateWindowTitle();
	Centre();
}

void ProgramInputDialog::CreateMenus() {
	wxMenuBar * menuBar = new wxMenuBar;
	wxMenu * file = new wxMenu;
	file->Append(wxID_NEW, _("&New\tCtrl+N"));
	file->Append(wxID_OPEN, _("&Open ...\tCtrl+O"));
	file->Append(wxID_SAVE, _("&Save Input ...\tCtrl+S"));
	file->Append(wxID_CLOSE, _("&Close Window\tCtrl+W"));
	file->AppendSeparator();
	file->Append(wxID_EXIT, _("&Quit\tCtrl+Q"));
	menuBar->Append(file, _("&File"));
	wxMenu * edit = new wxMenu;
	edit->Append(wxID_COPY, _("&Copy\tCtrl+C"));
	edit->AppendSeparator();
	edit->Append(wxID_PREFERENCES, _("Global Pr&eferences"));
	menuBar->Append(edit, _("&Edit"));
	wxMenu * window = new wxMenu;
	window->Append(MMP_MOLECULEDISPLAYWINDOW, _("&Molecule Display"));
	window->Append(MMP_COORDSWINDOW, _("&Coordinates"));
	menuBar->Append(window, _("&Subwindow"));
	SetMenuBar(menuBar);

	// These would otherwise reach the molecule window, which has its own.
	Bind(wxEVT_MENU, &ProgramInputDialog::OnSave, this, wxID_SAVE);
	Bind(wxEVT_MENU, &ProgramInputDialog::OnCopy, this, wxID_COPY);
	Bind(wxEVT_MENU, &ProgramInputDialog::OnClose, this, wxID_CLOSE);
	Bind(wxEVT_UPDATE_UI, &ProgramInputDialog::OnUpdateSave, this, wxID_SAVE);
	Bind(wxEVT_UPDATE_UI, &ProgramInputDialog::OnUpdateCopy, this, wxID_COPY);
}

void ProgramInputDialog::CreateControls() {
	wxPanel * panel = new wxPanel(this);
	wxBoxSizer * outer = new wxBoxSizer(wxVERTICAL);
	panel->SetSizer(outer);
	wxBoxSizer * middle = new wxBoxSizer(wxHORIZONTAL);
	outer->Add(middle, 1, wxEXPAND);

	options_ = new wxScrolledWindow(panel, wxID_ANY, wxDefaultPosition, wxDefaultSize,
									wxVSCROLL | wxTAB_TRAVERSAL);
	wxBoxSizer * options = new wxBoxSizer(wxVERTICAL);
	CreateOptions(options_, options);
	options_->SetSizer(options);
	options_->SetScrollRate(0, 10);
	ScrollInsteadOfChanging(options_, options_);
	// As wide as the widest group, so that showing and hiding does not move the preview.
	const int width = options->GetMinSize().x +
					  std::max(0, wxSystemSettings::GetMetric(wxSYS_VSCROLL_X, this)) + 6;
	options_->SetMinSize(wxSize(width, 100));
	middle->Add(options_, 0, wxEXPAND);

	wxBoxSizer * right = new wxBoxSizer(wxVERTICAL);
	middle->Add(right, 1, wxEXPAND | wxALL, 6);
	preview_ = new wxNotebook(panel, wxID_ANY);
	preview_->SetMinSize(wxSize(320, 120));
	right->Add(preview_, 3, wxEXPAND);
	right->Add(new wxStaticText(panel, wxID_ANY, _("Checks")), 0, wxTOP | wxBOTTOM, 4);
	issuesText_ = new wxTextCtrl(panel, wxID_ANY, wxEmptyString, wxDefaultPosition, wxSize(320, 70),
								 wxTE_MULTILINE | wxTE_READONLY | wxTE_WORDWRAP);
	right->Add(issuesText_, 1, wxEXPAND);
	CreateRunControls(panel, right);

	wxBoxSizer * buttons = new wxBoxSizer(wxHORIZONTAL);
	outer->Add(buttons, 0, wxALIGN_RIGHT | wxALL, 6);
	// Not wxID_SAVE and wxID_COPY: their update events reach the molecule window.
	copyButton_ = new wxButton(panel, wxID_ANY, _("Copy"));
	copyButton_->SetToolTip(_("Copy the text of the file on show"));
	saveButton_ = new wxButton(panel, wxID_ANY, _("Save..."));
	buttons->Add(copyButton_, 0, wxRIGHT, 8);
	buttons->Add(saveButton_);

	wxBoxSizer * frameSizer = new wxBoxSizer(wxVERTICAL);
	frameSizer->Add(panel, 1, wxEXPAND);
	SetSizer(frameSizer);
	const wxSize smallest = frameSizer->ComputeFittingWindowSize(this);
	SetMinSize(smallest);
	wxSize size(1000, 860);
	size.DecTo(wxGetClientDisplayRect().GetSize());
	size.IncTo(smallest);
	SetSize(size);

	programChoice_->Bind(wxEVT_CHOICE, &ProgramInputDialog::OnProgram, this);
	taskChoice_->Bind(wxEVT_CHOICE, &ProgramInputDialog::OnTask, this);
	methodChoice_->Bind(wxEVT_CHOICE, &ProgramInputDialog::OnMethod, this);
	functionalCombo_->Bind(wxEVT_TEXT, &ProgramInputDialog::OnFunctional, this);
	functionalCombo_->Bind(wxEVT_COMBOBOX, &ProgramInputDialog::OnFunctional, this);
	for (wxComboBox * combo : {basisCombo_, scfFittingCombo_, correlationFittingCombo_}) {
		combo->Bind(wxEVT_TEXT, &ProgramInputDialog::OnChange, this);
		combo->Bind(wxEVT_COMBOBOX, &ProgramInputDialog::OnChange, this);
	}
	for (wxTextCtrl * text : {titleText_, scfIterationsText_, scfToleranceText_, dielectricText_,
							  stepsText_, gradientText_, temperatureText_, pressureText_})
		text->Bind(wxEVT_TEXT, &ProgramInputDialog::OnChange, this);
	for (wxSpinCtrl * spin :
		 {chargeSpin_, multiplicitySpin_, excitedCountSpin_, excitedTargetSpin_, symmetrySpin_}) {
		spin->Bind(wxEVT_TEXT, &ProgramInputDialog::OnChange, this);
		spin->Bind(wxEVT_SPINCTRL, &ProgramInputDialog::OnChange, this);
	}
	for (wxCheckBox * check :
		 {cartesianCheck_, densityFittingCheck_, frozenCoreCheck_, excitedCheck_, nmrCheck_,
		  couplingCheck_, polarizabilityCheck_, ramanCheck_})
		check->Bind(wxEVT_CHECKBOX, &ProgramInputDialog::OnChange, this);
	for (wxChoice * choice : {solvationChoice_, excitedMethodChoice_, excitedSpinChoice_})
		choice->Bind(wxEVT_CHOICE, &ProgramInputDialog::OnChange, this);
	saveButton_->Bind(wxEVT_BUTTON, &ProgramInputDialog::OnSave, this);
	copyButton_->Bind(wxEVT_BUTTON, &ProgramInputDialog::OnCopy, this);
}

void ProgramInputDialog::CreateRunControls(wxWindow * parent, wxSizer * sizer) {
	wxBoxSizer * executable = new wxBoxSizer(wxHORIZONTAL);
	sizer->Add(executable, 0, wxEXPAND | wxTOP, 8);
	executableLabel_ = new wxStaticText(parent, wxID_ANY, wxEmptyString);
	executableText_ = new wxTextCtrl(parent, wxID_ANY);
	wxButton * browse = new wxButton(parent, wxID_ANY, _("Browse..."));
	executable->Add(executableLabel_, 0, wxALIGN_CENTER_VERTICAL | wxRIGHT, 8);
	executable->Add(executableText_, 1, wxALIGN_CENTER_VERTICAL | wxRIGHT, 8);
	executable->Add(browse, 0);

	wxBoxSizer * controls = new wxBoxSizer(wxHORIZONTAL);
	sizer->Add(controls, 0, wxEXPAND | wxTOP, 4);
	runButton_ = new wxButton(parent, wxID_ANY, _("Run..."));
	runButton_->SetToolTip(_("Save the input files and start the program on them"));
	stopButton_ = new wxButton(parent, wxID_ANY, _("Stop"));
	openCheck_ = new wxCheckBox(parent, wxID_ANY, _("Open result when finished"));
	openCheck_->SetValue(true);
	statusText_ = new wxStaticText(parent, wxID_ANY, wxEmptyString, wxDefaultPosition,
								   wxDefaultSize, wxST_ELLIPSIZE_END | wxST_NO_AUTORESIZE);
	controls->Add(runButton_, 0, wxRIGHT, 8);
	controls->Add(stopButton_, 0, wxRIGHT, 8);
	controls->Add(openCheck_, 0, wxALIGN_CENTER_VERTICAL | wxRIGHT, 8);
	controls->Add(statusText_, 1, wxALIGN_CENTER_VERTICAL);

	reasonText_ = new wxStaticText(parent, wxID_ANY, wxEmptyString, wxDefaultPosition,
								   wxDefaultSize, wxST_ELLIPSIZE_END | wxST_NO_AUTORESIZE);
	sizer->Add(reasonText_, 0, wxEXPAND | wxTOP, 2);

	logText_ = new wxTextCtrl(parent, wxID_ANY, wxEmptyString, wxDefaultPosition, wxSize(320, 100),
							  wxTE_MULTILINE | wxTE_READONLY | wxTE_DONTWRAP | wxTE_RICH2);
	logText_->SetFont(wxFont(wxFontInfo().Family(wxFONTFAMILY_TELETYPE)));
	sizer->Add(logText_, 4, wxEXPAND | wxTOP, 4);

	executableText_->Bind(wxEVT_TEXT, &ProgramInputDialog::OnExecutable, this);
	browse->Bind(wxEVT_BUTTON, &ProgramInputDialog::OnBrowse, this);
	runButton_->Bind(wxEVT_BUTTON, &ProgramInputDialog::OnRun, this);
	stopButton_->Bind(wxEVT_BUTTON, &ProgramInputDialog::OnStop, this);
}

void ProgramInputDialog::CreateOptions(wxWindow * parent, wxSizer * sizer) {
	const mmp::ProgramInput defaults;
	const auto choice = [](wxWindow * owner, const wxArrayString & entries) {
		wxChoice * result =
			new wxChoice(owner, wxID_ANY, wxDefaultPosition, wxDefaultSize, entries);
		if (!entries.empty()) result->SetSelection(0);
		return result;
	};
	const auto combo = [](wxWindow * owner, const std::string & value) {
		return new wxComboBox(owner, wxID_ANY, wxString::FromUTF8(value.c_str()), wxDefaultPosition,
							  wxSize(200, -1));
	};
	const auto text = [](wxWindow * owner, const wxString & value) {
		return new wxTextCtrl(owner, wxID_ANY, value, wxDefaultPosition, wxSize(90, -1));
	};
	const auto optional = [&text](wxWindow * owner) {
		wxTextCtrl * result = text(owner, wxEmptyString);
		result->SetHint(_("default"));
		result->SetToolTip(_("Empty: the program's default"));
		return result;
	};
	const auto number = [&text](wxWindow * owner, double value) {
		return text(owner, wxString::Format(wxT("%g"), value));
	};
	const auto spin = [](wxWindow * owner, long low, long high, long value) {
		return new wxSpinCtrl(owner, wxID_ANY, wxEmptyString, wxDefaultPosition, wxDefaultSize,
							  wxSP_ARROW_KEYS, static_cast<int>(low), static_cast<int>(high),
							  static_cast<int>(value));
	};
	const auto check = [](wxWindow * owner, const wxString & name, bool value) {
		wxCheckBox * result = new wxCheckBox(owner, wxID_ANY, name);
		result->SetValue(value);
		return result;
	};

	Group calculation(parent, sizer, _("Calculation"));
	wxArrayString programs;
	programs.Add(wxT("metalquicha"));
	programs.Add(wxT("terco"));
	programChoice_ = choice(calculation.Parent(), programs);
	calculation.Row(_("Program"), programChoice_);
	taskChoice_ = choice(calculation.Parent(), wxArrayString());
	calculation.Row(_("Calculation"), taskChoice_);
	methodChoice_ = choice(calculation.Parent(), wxArrayString());
	calculation.Row(_("Method"), methodChoice_);
	functionalCombo_ = combo(calculation.Parent(), defaults.functional);
	functionalLabel_ = calculation.Row(_("Functional"), functionalCombo_);
	wantedFunctional_ = functionalCombo_->GetValue();
	basisCombo_ = combo(calculation.Parent(), defaults.basis);
	basisLabel_ = calculation.Row(_("Basis set"), basisCombo_);
	cartesianCheck_ =
		check(calculation.Parent(), _("Cartesian basis functions"), defaults.cartesianBasis);
	calculation.Row(cartesianCheck_);
	chargeSpin_ = spin(calculation.Parent(), -kMostCharge, kMostCharge, defaults.charge);
	calculation.Row(_("Charge"), chargeSpin_);
	multiplicitySpin_ = spin(calculation.Parent(), 1, kMostCount, defaults.multiplicity);
	calculation.Row(_("Multiplicity"), multiplicitySpin_);
	titleText_ = text(calculation.Parent(), wxEmptyString);
	calculation.Row(_("Title"), titleText_);

	Group scf(parent, sizer, _("SCF"));
	scfBox_ = scf.box;
	densityFittingCheck_ = check(scf.Parent(), _("Density fitting"), defaults.scf.densityFitted);
	scf.Row(densityFittingCheck_);
	scfFittingCombo_ = combo(scf.Parent(), defaults.scf.fittingBasis);
	scfFittingLabel_ = scf.Row(_("Fitting basis"), scfFittingCombo_);
	scfIterationsText_ = optional(scf.Parent());
	scf.Row(_("Max iterations"), scfIterationsText_);
	scfToleranceText_ = optional(scf.Parent());
	scf.Row(_("Energy tolerance"), scfToleranceText_);

	Group correlation(parent, sizer, _("Correlation"));
	correlationBox_ = correlation.box;
	correlationFittingCombo_ = combo(correlation.Parent(), defaults.correlation.fittingBasis);
	correlationFittingLabel_ = correlation.Row(_("RI fitting basis"), correlationFittingCombo_);
	frozenCoreCheck_ =
		check(correlation.Parent(), _("Frozen core"), defaults.correlation.frozenCore);
	correlation.Row(frozenCoreCheck_);

	Group solvation(parent, sizer, _("Solvation"));
	wxArrayString models;
	models.Add(_("None"));
	models.Add(wxT("C-PCM"));
	models.Add(wxT("IEF-PCM"));
	solvationChoice_ = choice(solvation.Parent(), models);
	solvation.Row(_("Model"), solvationChoice_);
	dielectricText_ = number(solvation.Parent(), defaults.solvation.dielectric);
	solvation.Row(_("Dielectric constant"), dielectricText_);

	Group excited(parent, sizer, _("Excited states"));
	excitedBox_ = excited.box;
	excitedCheck_ =
		check(excited.Parent(), _("Compute excited states"), defaults.excitedStates.enabled);
	excited.Row(excitedCheck_);
	excitedCountSpin_ = spin(excited.Parent(), 1, kMostCount, defaults.excitedStates.count);
	excited.Row(_("Number of states"), excitedCountSpin_);
	wxArrayString approximations;
	approximations.Add(wxT("TDA"));
	approximations.Add(_("Full (RPA/TDDFT)"));
	excitedMethodChoice_ = choice(excited.Parent(), approximations);
	excited.Row(_("Approximation"), excitedMethodChoice_);
	wxArrayString spins;
	spins.Add(_("Singlet"));
	spins.Add(_("Triplet"));
	spins.Add(_("Both"));
	excitedSpinChoice_ = choice(excited.Parent(), spins);
	excitedSpinLabel_ = excited.Row(_("Spin"), excitedSpinChoice_);
	excitedTargetSpin_ = spin(excited.Parent(), 1, kMostCount, defaults.excitedStates.target);
	excitedTargetLabel_ = excited.Row(_("State to follow"), excitedTargetSpin_);

	Group properties(parent, sizer, _("Properties"));
	propertiesBox_ = properties.box;
	nmrCheck_ = check(properties.Parent(), _("NMR shielding"), false);
	properties.Row(nmrCheck_);
	couplingCheck_ = check(properties.Parent(), _("Spin-spin coupling"), false);
	properties.Row(couplingCheck_);
	polarizabilityCheck_ = check(properties.Parent(), _("Polarizability"), false);
	properties.Row(polarizabilityCheck_);
	ramanCheck_ = check(properties.Parent(), _("Raman intensities"), false);
	properties.Row(ramanCheck_);

	Group optimization(parent, sizer, _("Optimization"));
	optimizationBox_ = optimization.box;
	stepsText_ = optional(optimization.Parent());
	optimization.Row(_("Max steps"), stepsText_);
	gradientText_ = optional(optimization.Parent());
	optimization.Row(_("Gradient tolerance"), gradientText_);

	Group thermo(parent, sizer, _("Thermochemistry"));
	thermoBox_ = thermo.box;
	temperatureText_ = number(thermo.Parent(), defaults.thermochemistry.temperature);
	thermo.Row(_("Temperature (K)"), temperatureText_);
	pressureText_ = number(thermo.Parent(), defaults.thermochemistry.pressure);
	thermo.Row(_("Pressure (atm)"), pressureText_);
	symmetrySpin_ = spin(thermo.Parent(), 1, kMostCount, defaults.thermochemistry.symmetryNumber);
	symmetryLabel_ = thermo.Row(_("Symmetry number"), symmetrySpin_);
	sizer->AddSpacer(6);
}

InputProgram ProgramInputDialog::Program() const {
	return programChoice_->GetSelection() == 1 ? InputProgram::Terco : InputProgram::Metalquicha;
}

InputTask ProgramInputDialog::Task() const {
	const int chosen = taskChoice_->GetSelection();
	return chosen >= 0 && chosen < static_cast<int>(tasks_.size()) ? tasks_[chosen]
																   : InputTask::Energy;
}

InputMethod ProgramInputDialog::Method() const {
	const int chosen = methodChoice_->GetSelection();
	return chosen >= 0 && chosen < static_cast<int>(methods_.size()) ? methods_[chosen]
																	 : InputMethod::HartreeFock;
}

void ProgramInputDialog::ShowProgram() {
	const InputProgram program = Program();

	tasks_.clear();
	taskChoice_->Clear();
	// Without both in one run, the optimization comes first.
	const InputTask task = mmp::Offers(program, wantedTask_) ? wantedTask_ : InputTask::Optimize;
	for (InputTask offered : kTasks) {
		if (!mmp::Offers(program, offered)) continue;
		if (offered == task)
			taskChoice_->SetSelection(taskChoice_->Append(TaskName(offered)));
		else
			taskChoice_->Append(TaskName(offered));
		tasks_.push_back(offered);
	}

	methods_.clear();
	methodChoice_->Clear();
	const InputMethod method = Substitute(program, wantedMethod_);
	for (InputMethod offered : kMethods) {
		if (!mmp::Offers(program, offered)) continue;
		const int entry = methodChoice_->Append(MethodName(offered));
		if (offered == method) methodChoice_->SetSelection(entry);
		methods_.push_back(offered);
	}

	SetEntries(functionalCombo_, mmp::OfferedFunctionals(program));
	functionalCombo_->ChangeValue(FunctionalFor(program, wantedFunctional_));
	SetEntries(basisCombo_, mmp::OfferedBases(program));
	SetEntries(scfFittingCombo_, mmp::OfferedScfFittingBases(program));
	SetEntries(correlationFittingCombo_, mmp::OfferedCorrelationFittingBases(program));
}

ProgramInputDialog::Shown ProgramInputDialog::Applicable() const {
	const bool terco = Program() == InputProgram::Terco;
	const InputTask task = Task();
	const InputMethod method = Method();
	const bool xtb = IsXtb(method);
	const bool dft = method == InputMethod::Dft;
	const bool scfOnly = dft || method == InputMethod::HartreeFock;
	const bool optimizes = task == InputTask::Optimize || task == InputTask::OptimizeAndFrequencies;

	Shown shown;
	shown.functional = dft;
	shown.basis = !xtb;
	shown.densityFitting = !xtb;
	// metalquicha has one auxiliary basis, and RI methods use the correlation's.
	shown.scfFittingBasis = !xtb && (terco || !IsRi(method));
	// DFT for the double hybrids.
	shown.correlation = !xtb && method != InputMethod::HartreeFock;
	shown.correlationFittingBasis = IsRi(method) || (terco && dft);
	shown.excitedStates = scfOnly;
	shown.excitedSpin = !terco;
	shown.excitedTarget = terco && (optimizes || task == InputTask::Gradient);
	shown.properties = scfOnly;
	shown.magneticAndRaman = !terco;
	shown.optimization = optimizes;
	shown.thermochemistry =
		task == InputTask::Frequencies || task == InputTask::OptimizeAndFrequencies;
	shown.symmetryNumber = terco;
	return shown;
}

void ProgramInputDialog::ShowOptions() {
	const Shown shown = Applicable();
	// Groups first: showing a group shows all that is in it.
	wxSizer * options = options_->GetSizer();
	options->Show(scfBox_, true, true);
	options->Show(correlationBox_, shown.correlation, true);
	options->Show(excitedBox_, shown.excitedStates, true);
	options->Show(propertiesBox_, shown.properties, true);
	options->Show(optimizationBox_, shown.optimization, true);
	options->Show(thermoBox_, shown.thermochemistry, true);
	if (correlationBox_->GetStaticBox()->IsShown())
		correlationBox_->GetStaticBox()->SetLabel(
			Method() == InputMethod::Dft ? _("Correlation (double hybrids)") : _("Correlation"));

	const auto row = [](wxWindow * label, wxWindow * control, bool show) {
		label->Show(show);
		control->Show(show);
	};
	row(functionalLabel_, functionalCombo_, shown.functional);
	row(basisLabel_, basisCombo_, shown.basis);
	cartesianCheck_->Show(shown.basis);
	densityFittingCheck_->Show(shown.densityFitting);
	row(scfFittingLabel_, scfFittingCombo_, shown.scfFittingBasis);
	if (shown.correlation) {
		row(correlationFittingLabel_, correlationFittingCombo_, shown.correlationFittingBasis);
		frozenCoreCheck_->Show(true);
	}
	if (shown.excitedStates) {
		row(excitedSpinLabel_, excitedSpinChoice_, shown.excitedSpin);
		row(excitedTargetLabel_, excitedTargetSpin_, shown.excitedTarget);
	}
	if (shown.properties) {
		nmrCheck_->Show(shown.magneticAndRaman);
		couplingCheck_->Show(shown.magneticAndRaman);
		ramanCheck_->Show(shown.magneticAndRaman);
	}
	if (shown.thermochemistry) row(symmetryLabel_, symmetrySpin_, shown.symmetryNumber);

	// Disabled: waits for another option of its group.
	scfFittingCombo_->Enable(densityFittingCheck_->GetValue());
	dielectricText_->Enable(solvationChoice_->GetSelection() > 0);
	for (wxWindow * control : std::initializer_list<wxWindow *>{
			 excitedCountSpin_, excitedMethodChoice_, excitedSpinChoice_, excitedTargetSpin_})
		control->Enable(excitedCheck_->GetValue());

	options_->FitInside();
	options_->Layout();
	options_->Refresh();
}

ProgramInputDialog::Settings ProgramInputDialog::ReadSettings() const {
	const Shown shown = Applicable();
	Settings settings;
	mmp::ProgramInput & input = settings.input;

	const auto notANumber = [&settings](const wxString & field, const wxString & kind) {
		settings.problems.push_back(wxString::Format(_("%s is not %s."), field, kind));
	};
	const auto real = [&notANumber](const wxTextCtrl * text, const wxString & field,
									double & value) {
		if (const std::optional<double> entered = Real(Trimmed(text->GetValue())))
			value = *entered;
		else
			notANumber(field, _("a number"));
	};
	const auto whole = [&notANumber](const wxSpinCtrl * spin, const wxString & field,
									 long & value) {
		// The text, which the control's value follows only after the focus has left.
		if (const std::optional<long> entered = Whole(Trimmed(spin->GetTextValue())))
			value = *entered;
		else
			notANumber(field, _("a whole number"));
	};
	// Empty is the program's default.
	const auto optionalReal = [&notANumber](const wxTextCtrl * text, const wxString & field,
											std::optional<double> & value) {
		const wxString entry = Trimmed(text->GetValue());
		if (entry.empty()) return;
		value = Real(entry);
		if (!value) notANumber(field, _("a number"));
	};
	const auto optionalWhole = [&notANumber](const wxTextCtrl * text, const wxString & field,
											 std::optional<long> & value) {
		const wxString entry = Trimmed(text->GetValue());
		if (entry.empty()) return;
		value = Whole(entry);
		if (!value) notANumber(field, _("a whole number"));
	};
	const auto string = [](const wxComboBox * combo) { return ToStd(Trimmed(combo->GetValue())); };

	input.program = Program();
	input.task = Task();
	input.method = Method();
	input.title = ToStd(Trimmed(titleText_->GetValue()));
	if (shown.functional) input.functional = string(functionalCombo_);
	if (shown.basis) {
		input.basis = string(basisCombo_);
		input.cartesianBasis = cartesianCheck_->GetValue();
	}
	whole(chargeSpin_, _("Charge"), input.charge);
	whole(multiplicitySpin_, _("Multiplicity"), input.multiplicity);

	if (shown.densityFitting) input.scf.densityFitted = densityFittingCheck_->GetValue();
	if (shown.scfFittingBasis && input.scf.densityFitted)
		input.scf.fittingBasis = string(scfFittingCombo_);
	optionalWhole(scfIterationsText_, _("SCF max iterations"), input.scf.maxIterations);
	optionalReal(scfToleranceText_, _("SCF energy tolerance"), input.scf.energyTolerance);

	if (shown.correlationFittingBasis)
		input.correlation.fittingBasis = string(correlationFittingCombo_);
	if (shown.correlation) input.correlation.frozenCore = frozenCoreCheck_->GetValue();

	const mmp::InputSolvation models[] = {mmp::InputSolvation::None, mmp::InputSolvation::Cpcm,
										  mmp::InputSolvation::Iefpcm};
	input.solvation.model = models[std::clamp(solvationChoice_->GetSelection(), 0, 2)];
	if (input.solvation.model != mmp::InputSolvation::None)
		real(dielectricText_, _("Dielectric constant"), input.solvation.dielectric);

	if (shown.excitedStates && excitedCheck_->GetValue()) {
		mmp::ProgramInput::ExcitedStates & states = input.excitedStates;
		states.enabled = true;
		whole(excitedCountSpin_, _("Number of states"), states.count);
		states.method = excitedMethodChoice_->GetSelection() == 1 ? mmp::ExcitedStateMethod::Rpa
																  : mmp::ExcitedStateMethod::Tda;
		if (shown.excitedSpin) {
			const mmp::ExcitedStateSpin spins[] = {mmp::ExcitedStateSpin::Singlet,
												   mmp::ExcitedStateSpin::Triplet,
												   mmp::ExcitedStateSpin::Both};
			states.spin = spins[std::clamp(excitedSpinChoice_->GetSelection(), 0, 2)];
		}
		if (shown.excitedTarget) whole(excitedTargetSpin_, _("State to follow"), states.target);
	}

	if (shown.properties) {
		input.properties.polarizability = polarizabilityCheck_->GetValue();
		if (shown.magneticAndRaman) {
			input.properties.nmrShielding = nmrCheck_->GetValue();
			input.properties.spinSpinCoupling = couplingCheck_->GetValue();
			input.properties.raman = ramanCheck_->GetValue();
		}
	}
	if (shown.optimization) {
		optionalWhole(stepsText_, _("Max optimization steps"), input.optimization.maxSteps);
		optionalReal(gradientText_, _("Gradient tolerance"), input.optimization.gradientTolerance);
	}
	if (shown.thermochemistry) {
		real(temperatureText_, _("Temperature"), input.thermochemistry.temperature);
		real(pressureText_, _("Pressure"), input.thermochemistry.pressure);
		if (shown.symmetryNumber)
			whole(symmetrySpin_, _("Symmetry number"), input.thermochemistry.symmetryNumber);
	}
	return settings;
}

void ProgramInputDialog::Rebuild() {
	ShowOptions();
	const Settings settings = ReadSettings();
	const std::vector<mmp::InputIssue> issues = mmp::CheckProgramInput(settings.input, geometry_);
	ShowFiles(mmp::WriteProgramInput(settings.input, geometry_,
									 ToStd(StemFromPath(parent_->GetFilePath()))));
	ShowIssues(settings, issues);
	blocked_ = !settings.problems.empty() ||
			   std::any_of(issues.begin(), issues.end(),
						   [](const mmp::InputIssue & issue) { return issue.blocks; });
	saveButton_->Enable(!blocked_);
	saveButton_->SetToolTip(blocked_ ? _("Solve the problems listed under Checks first")
									 : _("Save the input files"));
	// A field that is not a number is missing from the text.
	copyButton_->Enable(settings.problems.empty());
	ShowRunState();
}

void ProgramInputDialog::ShowFiles(const std::vector<mmp::InputFile> & files) {
	while (preview_->GetPageCount() > files.size()) {
		preview_->DeletePage(preview_->GetPageCount() - 1);
		pageTexts_.pop_back();
	}
	for (std::size_t i = 0; i < files.size(); i++) {
		const wxString name = wxString::FromUTF8(files[i].name.c_str());
		if (i == preview_->GetPageCount()) {
			wxTextCtrl * text =
				new wxTextCtrl(preview_, wxID_ANY, wxEmptyString, wxDefaultPosition, wxDefaultSize,
							   wxTE_MULTILINE | wxTE_READONLY | wxTE_DONTWRAP);
			text->SetFont(wxFont(wxFontInfo().Family(wxFONTFAMILY_TELETYPE)));
			preview_->AddPage(text, name);
			pageTexts_.emplace_back();
		}
		if (preview_->GetPageText(i) != name) preview_->SetPageText(i, name);
		if (pageTexts_[i] == files[i].text) continue;
		pageTexts_[i] = files[i].text;
		wxTextCtrl * text = static_cast<wxTextCtrl *>(preview_->GetPage(i));
		// Keep the line at the top where it was.
		wxTextCoord column = 0;
		wxTextCoord line = 0;
		const bool placed = text->HitTest(wxPoint(2, 2), &column, &line) != wxTE_HT_UNKNOWN;
		text->ChangeValue(wxString::FromUTF8(files[i].text.data(), files[i].text.size()));
		if (placed && line > 0) {
			text->ShowPosition(text->GetLastPosition());
			text->ShowPosition(
				text->XYToPosition(0, std::min<long>(line, text->GetNumberOfLines() - 1)));
		} else {
			text->ShowPosition(0);
		}
	}
}

void ProgramInputDialog::ShowIssues(const Settings & settings,
									const std::vector<mmp::InputIssue> & issues) {
	wxString text;
	for (const wxString & problem : settings.problems) text += _("Problem: ") + problem + wxT("\n");
	for (const bool blocking : {true, false})
		for (const mmp::InputIssue & issue : issues)
			if (issue.blocks == blocking)
				text += (blocking ? _("Problem: ") : _("Note: ")) +
						wxString::FromUTF8(issue.text.c_str()) + wxT("\n");
	if (text.empty()) text = _("No problems found.");
	if (issuesText_->GetValue() != text) issuesText_->ChangeValue(text);
}

void ProgramInputDialog::FrameChanged() {
	// A mode animation displaces the atoms on every tick; keep the geometry at rest.
	if (parent_->IsModeAnimating()) return;
	MoleculeData * data = parent_->GetData();
	const Frame & frame = *data->GetCurrentFramePtr();
	mmp::InputGeometry geometry = mmp::InputGeometryOf(frame);
	const long charge = frame.GetNumElectrons() - data->GetNumElectrons();
	// 0 is a file that does not say.
	const long multiplicity = std::max<long>(data->GetMultiplicity(), 1);

	const bool moved =
		geometry.elements != geometry_.elements || geometry.coordinates != geometry_.coordinates;
	bool changed = moved || pageTexts_.empty();
	geometry_ = std::move(geometry);
	if (moleculeCharge_ != charge) {
		moleculeCharge_ = charge;
		chargeSpin_->SetValue(static_cast<int>(charge));
		changed = true;
	}
	if (moleculeMultiplicity_ != multiplicity) {
		moleculeMultiplicity_ = multiplicity;
		multiplicitySpin_->SetValue(static_cast<int>(multiplicity));
		changed = true;
	}
	if (changed) Rebuild();
}

void ProgramInputDialog::UpdateWindowTitle() {
	SetTitle(parent_->GetTitle() + wxT(" ") + _("Metalquicha and terco Input"));
	// The file names follow the molecule's.
	Rebuild();
}

wxTextCtrl * ProgramInputDialog::CurrentPreview() const {
	return static_cast<wxTextCtrl *>(preview_->GetCurrentPage());
}

wxString ProgramInputDialog::CannotRun() const {
	const wxString name = ProgramName(Program());
	if (runner_.Running()) return _("A calculation is running.");
	if (blocked_) return _("To run, solve the problems listed under Checks.");
	const wxString path = Trimmed(executableText_->GetValue());
	if (path.empty()) return wxString::Format(_("To run, choose the %s executable."), name);
	const wxFileName file(path);
	if (!file.IsAbsolute())
		return wxString::Format(_("To run, give the full path of the %s executable."), name);
	if (!file.FileExists() || !file.IsFileExecutable())
		return wxString::Format(_("To run, choose the %s executable: this is not one."), name);
	return wxString();
}

void ProgramInputDialog::ShowRunState() {
	const wxString reason = CannotRun();
	runButton_->Enable(reason.empty());
	stopButton_->Enable(runner_.Running() && !runner_.Stopping());
	if (reasonText_->GetLabelText() != reason) {
		reasonText_->SetLabelText(reason);
		reasonText_->SetToolTip(reason);
	}
}

void ProgramInputDialog::ShowExecutable() {
	const InputProgram program = Program();
	executableLabel_->SetLabel(wxString::Format(_("%s executable"), ProgramName(program)));
	executableText_->ChangeValue(wxConfigBase::Get()->Read(ExecutableKey(program), wxEmptyString));
	executableText_->GetContainingSizer()->Layout();
}

void ProgramInputDialog::ShowElapsed() {
	statusText_->SetLabelText(
		wxString::Format(runner_.Stopping() ? _("Stopping... %s") : _("Running... %s"),
						 Duration(std::chrono::steady_clock::now() - run_.started)));
}

void ProgramInputDialog::AppendLog(const wxString & text) {
	if (logText_->GetLastPosition() > kMostLog) {
		logText_->Remove(0, logText_->GetLastPosition() / 2);
		logText_->Replace(0, 0, _("[earlier output dropped]") + wxT("\n"));
		logText_->SetInsertionPointEnd();
	}
	logText_->AppendText(text);
}

void ProgramInputDialog::StartRun() {
	if (!CannotRun().empty()) return;
	const wxString executable = Trimmed(executableText_->GetValue());
	const std::optional<SavedInput> saved = Save(executable);
	// A run may have started while the dialogs were up.
	if (!saved || runner_.Running()) return;
	wxConfigBase::Get()->Write(ExecutableKey(saved->program), executable);
	wxConfigBase::Get()->Flush();

	run_ = Run();
	run_.program = saved->program;
	run_.result =
		wxFileName(saved->directory, wxString::FromUTF8(saved->plan.result.c_str())).GetFullPath();
	run_.files = saved->files;

	logText_->Clear();
	wxString command;
	for (const std::string & argument : saved->plan.arguments)
		command += wxT(" ") + wxString::FromUTF8(argument.c_str());
	AppendLog(wxString::Format(_("In %s:"), saved->directory) + wxT("\n") + command.Mid(1) +
			  wxT("\n\n"));
	run_.started = std::chrono::steady_clock::now();
	if (!runner_.Start(saved->plan)) {
		statusText_->SetLabelText(_("The program could not be started."));
		ShowRunState();
		return;
	}
	MMP_LOG_INFO("Started %s in %s", ToStd(executable).c_str(), ToStd(saved->directory).c_str());
	elapsedTimer_.Start(500);
	ShowElapsed();
	ShowRunState();
}

void ProgramInputDialog::RunFinished(int status, bool stopped) {
	elapsedTimer_.Stop();
	const wxString time = Duration(std::chrono::steady_clock::now() - run_.started);
	const bool written = wxFileName::FileExists(run_.result);
	const mmp::RunOutcome outcome = mmp::OutcomeOfExit(run_.program, status);
	wxString message;
	wxString open;
	if (stopped) {
		message = wxString::Format(_("Stopped after %s."), time);
	} else {
		switch (outcome) {
			case mmp::RunOutcome::Succeeded:
				if (!written) {
					message = wxString::Format(_("No result was written (%s)."),
											   wxFileName(run_.result).GetFullName());
				} else {
					message = wxString::Format(_("Finished in %s."), time);
					if (openCheck_->GetValue()) open = run_.result;
				}
				break;
			case mmp::RunOutcome::NotConverged:
				message = wxString::Format(_("Did not converge (%s)."), time);
				break;
			case mmp::RunOutcome::Failed:
				// Below 0 wx has no status: a signal, or nothing could be executed.
				message = status < 0
							  ? wxString::Format(_("Crashed or did not start (%s)."), time)
							  : wxString::Format(_("Failed, exit status %d (%s)."), status, time);
				break;
		}
	}
	statusText_->SetLabelText(message);
	statusText_->SetToolTip(message);
	// The status line is short: the log also names a result left unopened.
	AppendLog(wxT("\n") + message + wxT("\n"));
	// Not of a run that failed or was stopped: terco writes its error there.
	if (written && open.empty() && !stopped && outcome != mmp::RunOutcome::Failed)
		AppendLog(wxString::Format(_("Result: %s"), run_.result) + wxT("\n"));
	MMP_LOG_INFO("Run ended: %s", ToStd(message).c_str());
	ShowRunState();
	if (open.empty()) return;
	if (asking_)
		resultToOpen_ = open;
	else
		CallAfter([this, open] { OpenResult(open); });
}

void ProgramInputDialog::OpenResult(const wxString & path) { wxGetApp().createMainFrame(path); }

bool ProgramInputDialog::ConfirmClose(bool canVeto) {
	if (!runner_.Running()) return true;
	if (canVeto) {
		if (asking_) return false;
		asking_ = true;
		const int answer =
			wxMessageBox(_("A calculation is still running. Stop it and close?"),
						 _("Calculation running"), wxYES_NO | wxNO_DEFAULT | wxICON_WARNING, this);
		asking_ = false;
		if (answer != wxYES) {
			if (!resultToOpen_.empty()) {
				const wxString open = resultToOpen_;
				CallAfter([this, open] { OpenResult(open); });
				resultToOpen_.clear();
			}
			return false;
		}
	}
	runner_.Kill();
	elapsedTimer_.Stop();
	resultToOpen_.clear();
	return true;
}

std::optional<ProgramInputDialog::SavedInput>
ProgramInputDialog::Save(const wxString & executable) {
	parent_->StopAnimations(); // puts the atoms back at rest
	const Settings settings = ReadSettings();
	const std::vector<mmp::InputIssue> issues = mmp::CheckProgramInput(settings.input, geometry_);
	if (!settings.problems.empty() ||
		std::any_of(issues.begin(), issues.end(),
					[](const mmp::InputIssue & issue) { return issue.blocks; }))
		return std::nullopt;

	const bool terco = settings.input.program == InputProgram::Terco;
	const wxString extension = terco ? wxT("toml") : wxT("json");
	wxFileName molecule(parent_->GetFilePath());
	if (molecule.IsOk()) molecule.MakeAbsolute();
	const bool toRun = !executable.empty();
	const wxString heading =
		toRun ? (terco ? _("Save terco input and run") : _("Save metalquicha input and run"))
			  : (terco ? _("Save terco input") : _("Save metalquicha input"));
	wxFileDialog dialog(this, heading, molecule.GetPath(),
						StemFromPath(parent_->GetFilePath()) + wxT(".") + extension,
						terco ? _("terco input (*.toml)|*.toml|All files|*")
							  : _("metalquicha input (*.json)|*.json|All files|*"),
						wxFD_SAVE | wxFD_OVERWRITE_PROMPT);
	if (dialog.ShowModal() != wxID_OK) return std::nullopt;

	const wxString chosen = dialog.GetPath();
	const wxString stem = StemOfChoice(chosen);
	if (stem.empty()) {
		MessageAlert("The file name is empty; nothing was saved.");
		return std::nullopt;
	}
	const wxString directory = wxFileName(chosen).GetPath();
	const std::vector<mmp::InputFile> files =
		mmp::WriteProgramInput(settings.input, geometry_, ToStd(stem));

	SavedInput saved{settings.input.program,
					 directory,
					 mmp::PlanProgramRun(settings.input.program, settings.input.task,
										 ToStd(executable), ToStd(stem), ToStd(directory)),
					 {}};
	const auto inDirectory = [&directory](const std::string & name) {
		return wxFileName(directory, wxString::FromUTF8(name.c_str()));
	};
	std::vector<wxFileName> inputs;
	for (const mmp::InputFile & file : files) inputs.push_back(inDirectory(file.name));
	std::vector<wxFileName> outputs;
	for (const std::string & name : saved.plan.outputs) outputs.push_back(inDirectory(name));
	for (const std::vector<wxFileName> * paths : {&inputs, &outputs})
		for (const wxFileName & path : *paths) saved.files.push_back(path.GetFullPath());

	// The files of the run that is going on are not to be written over.
	if (runner_.Running())
		for (const wxFileName & path : inputs)
			if (std::find(run_.files.begin(), run_.files.end(), path.GetFullPath()) !=
				run_.files.end()) {
				MessageAlert(
					"The running calculation uses files of this name; save under another.");
				return std::nullopt;
			}

	// The dialog asked about the name it returned; ask about every other one.
	wxString existing;
	const auto note = [&existing, &molecule](const wxFileName & path) {
		existing += wxT("\n") + path.GetFullName();
		if (molecule.IsOk() && path.SameAs(molecule))
			existing += wxT(" ") + _("(the file this molecule was opened from)");
	};
	for (const wxFileName & path : inputs)
		if (path.GetFullPath() != chosen && path.FileExists()) note(path);
	bool earlierResults = false;
	if (toRun)
		for (const wxFileName & path : outputs)
			if (path.FileExists()) {
				note(path);
				earlierResults = true;
			}
	if (!existing.empty()) {
		wxString question = _("These files exist and will be replaced:") + wxT("\n") + existing;
		if (earlierResults)
			question +=
				wxT("\n\n") + _("Results of an earlier run are deleted before the program starts.");
		question += wxT("\n\n") + _("Replace them?");
		if (wxMessageBox(question, _("Replace files"), wxYES_NO | wxNO_DEFAULT | wxICON_WARNING,
						 this) != wxYES)
			return std::nullopt;
	}

	if (!WriteFiles(files, directory)) {
		const wxString message =
			wxString::Format(_("The input could not be saved in %s."), directory);
		MessageAlert(message.utf8_str());
		return std::nullopt;
	}
	MMP_LOG_INFO("Input saved as %s", ToStd(chosen).c_str());
	if (toRun)
		for (const wxFileName & path : outputs)
			if (path.FileExists() && !wxRemoveFile(path.GetFullPath())) {
				const wxString message = wxString::Format(
					_("The earlier result %s could not be deleted; the program was not started."),
					path.GetFullPath());
				MessageAlert(message.utf8_str());
				return std::nullopt;
			}
	return saved;
}

void ProgramInputDialog::OnChange(wxCommandEvent & WXUNUSED(event)) { Rebuild(); }

void ProgramInputDialog::OnProgram(wxCommandEvent & WXUNUSED(event)) {
	ShowExecutable();
	ShowProgram();
	Rebuild();
}

void ProgramInputDialog::OnTask(wxCommandEvent & WXUNUSED(event)) {
	wantedTask_ = Task();
	Rebuild();
}

void ProgramInputDialog::OnMethod(wxCommandEvent & WXUNUSED(event)) {
	wantedMethod_ = Method();
	Rebuild();
}

void ProgramInputDialog::OnFunctional(wxCommandEvent & WXUNUSED(event)) {
	wantedFunctional_ = functionalCombo_->GetValue();
	Rebuild();
}

void ProgramInputDialog::OnSave(wxCommandEvent & WXUNUSED(event)) { Save(); }

void ProgramInputDialog::OnExecutable(wxCommandEvent & WXUNUSED(event)) {
	// Remembered as typed: an unfinished path only keeps Run off.
	wxConfigBase::Get()->Write(ExecutableKey(Program()), Trimmed(executableText_->GetValue()));
	ShowRunState();
}

void ProgramInputDialog::OnBrowse(wxCommandEvent & WXUNUSED(event)) {
	const wxFileName current(Trimmed(executableText_->GetValue()));
	wxFileDialog dialog(this,
						wxString::Format(_("Choose the %s executable"), ProgramName(Program())),
						current.GetPath(), current.GetFullName(), wxFileSelectorDefaultWildcardStr,
						wxFD_OPEN | wxFD_FILE_MUST_EXIST);
	if (dialog.ShowModal() != wxID_OK) return;
	executableText_->SetValue(dialog.GetPath()); // remembered by OnExecutable
	wxConfigBase::Get()->Flush();
}

void ProgramInputDialog::OnRun(wxCommandEvent & WXUNUSED(event)) { StartRun(); }

void ProgramInputDialog::OnStop(wxCommandEvent & WXUNUSED(event)) {
	runner_.Stop();
	if (runner_.Running()) ShowElapsed();
	ShowRunState();
}

void ProgramInputDialog::OnElapsed(wxTimerEvent & WXUNUSED(event)) { ShowElapsed(); }

void ProgramInputDialog::OnCopy(wxCommandEvent & event) {
	// From the menu or Ctrl+C, a selection in a text field is what is meant.
	if (event.GetEventType() == wxEVT_MENU) {
		wxTextEntry * entry = dynamic_cast<wxTextEntry *>(FindFocus());
		if (entry && entry->CanCopy()) {
			entry->Copy();
			return;
		}
	}
	const wxTextCtrl * preview = CurrentPreview();
	if (preview && wxTheClipboard->Open()) {
		wxTheClipboard->SetData(new wxTextDataObject(preview->GetValue())); // takes ownership
		wxTheClipboard->Close();
	}
}

void ProgramInputDialog::OnUpdateSave(wxUpdateUIEvent & event) { event.Enable(!blocked_); }

void ProgramInputDialog::OnUpdateCopy(wxUpdateUIEvent & event) { event.Enable(true); }

void ProgramInputDialog::OnClose(wxCommandEvent & WXUNUSED(event)) {
	if (ConfirmClose(true)) parent_->CloseProgramInputWindow();
}

void ProgramInputDialog::OnCloseWindow(wxCloseEvent & event) {
	if (ConfirmClose(event.CanVeto()))
		parent_->CloseProgramInputWindow();
	else
		event.Veto();
}
