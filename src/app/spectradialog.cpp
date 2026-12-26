#include "Globals.h"
#include "mmp_gl.h"

#include "wx/wxprec.h"

#include "wx/wx.h"

#include "Frame.h"
#include "MolDisplayWin.h"
#include "WxCoreConvert.h"
#include "spectradialog.h"
#include "wxMolGraph.h"

#include <wx/clipbrd.h>

#include <algorithm>
#include <cmath>
#include <optional>

namespace {

const double kDefaultFwhm = 0.4; ///< eV
const int kCurvePoints = 800;
/// The plot's second set, the sticks, which are drawn over the curve.
const int kStickSet = 1;
/// More rows of couplings than this are not listed.
const std::size_t kMaxCouplingRows = 2000;

/// The number in a text field, in the user's or the C locale.
std::optional<double> Value(const wxString & text) {
	double value = 0.0;
	if (!text.ToDouble(&value) && !text.ToCDouble(&value)) return std::nullopt;
	if (!std::isfinite(value)) return std::nullopt;
	return value;
}

const char * DefaultWidth(int element) {
	return element == 1 ? "0.02" : "0.5"; // ppm
}

} // namespace

SpectraDialog::SpectraDialog(MolDisplayWin * parent)
	: wxFrame(parent, wxID_ANY, _("Spectra"), wxDefaultPosition, wxDefaultSize,
			  wxCAPTION | wxRESIZE_BORDER | wxSYSTEM_MENU | wxCLOSE_BOX),
	  parent_(parent) {
	CreateMenus();
	CreateControls();
	Bind(wxEVT_CLOSE_WINDOW, &SpectraDialog::OnCloseWindow, this);
	UpdateWindowTitle();
	FrameChanged();
	Centre();
}

void SpectraDialog::CreateMenus() {
	wxMenuBar * menuBar = new wxMenuBar;
	wxMenu * file = new wxMenu;
	file->Append(wxID_NEW, _("&New\tCtrl+N"));
	file->Append(wxID_OPEN, _("&Open ...\tCtrl+O"));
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
	window->Append(MMP_FREQUENCIESWINDOW, _("&Frequencies"));
	menuBar->Append(window, _("&Subwindow"));
	SetMenuBar(menuBar);

	Bind(wxEVT_MENU, &SpectraDialog::OnCopy, this, wxID_COPY);
	Bind(wxEVT_MENU, &SpectraDialog::OnClose, this, wxID_CLOSE);
}

void SpectraDialog::CreateControls() {
	panel_ = new wxPanel(this);
	wxBoxSizer * outer = new wxBoxSizer(wxVERTICAL);
	panel_->SetSizer(outer);

	auto label = [this](wxSizer * sizer, const wxString & text) {
		sizer->Add(new wxStaticText(panel_, wxID_ANY, text), 0, wxALIGN_CENTER_VERTICAL | wxLEFT,
				   10);
	};
	auto add = [](wxSizer * sizer, wxWindow * control) {
		sizer->Add(control, 0, wxALIGN_CENTER_VERTICAL | wxLEFT, 5);
	};

	wxBoxSizer * controls = new wxBoxSizer(wxHORIZONTAL);
	outer->Add(controls, 0, wxEXPAND | wxALL, 5);
	label(controls, _("Spectrum"));
	spectrumChoice_ = new wxChoice(panel_, wxID_ANY);
	add(controls, spectrumChoice_);

	uvControls_ = new wxBoxSizer(wxHORIZONTAL);
	controls->Add(uvControls_);
	label(uvControls_, _("Axis"));
	const wxString axes[] = {_("Energy (eV)"), _("Wavelength (nm)")};
	axisChoice_ = new wxChoice(panel_, wxID_ANY, wxDefaultPosition, wxDefaultSize, 2, axes);
	axisChoice_->SetSelection(0);
	add(uvControls_, axisChoice_);
	label(uvControls_, _("FWHM (eV)"));
	fwhmText_ = new wxTextCtrl(panel_, wxID_ANY, wxString::Format(wxT("%g"), kDefaultFwhm),
							   wxDefaultPosition, wxSize(70, -1));
	add(uvControls_, fwhmText_);

	nmrControls_ = new wxBoxSizer(wxHORIZONTAL);
	controls->Add(nmrControls_);
	label(nmrControls_, _("Element"));
	elementChoice_ = new wxChoice(panel_, wxID_ANY);
	add(nmrControls_, elementChoice_);
	label(nmrControls_, _("Width (ppm)"));
	widthText_ = new wxTextCtrl(panel_, wxID_ANY, wxEmptyString, wxDefaultPosition, wxSize(70, -1));
	add(nmrControls_, widthText_);
	label(nmrControls_, _("Reference shielding (ppm)"));
	referenceText_ =
		new wxTextCtrl(panel_, wxID_ANY, wxEmptyString, wxDefaultPosition, wxSize(90, -1));
	referenceText_->SetToolTip(
		_("The shielding of this element in the standard, computed with the same method and "
		  "basis. With it the axis is the chemical shift."));
	add(nmrControls_, referenceText_);

	wxBoxSizer * middle = new wxBoxSizer(wxHORIZONTAL);
	outer->Add(middle, 1, wxEXPAND | wxLEFT | wxRIGHT, 5);
	list_ = new wxListBox(panel_, wxID_ANY, wxDefaultPosition, wxSize(330, 320));
	middle->Add(list_, 0, wxEXPAND | wxALL, 5);
	graph_ = new wxMolGraph(panel_, wxID_ANY);
	graph_->SetMinSize(wxSize(540, 340));
	middle->Add(graph_, 1, wxEXPAND | wxALL, 5);

	note_ = new wxStaticText(panel_, wxID_ANY, wxEmptyString);
	outer->Add(note_, 0, wxLEFT | wxRIGHT | wxBOTTOM, 10);

	couplingBox_ = new wxBoxSizer(wxVERTICAL);
	outer->Add(couplingBox_, 0, wxEXPAND | wxLEFT | wxRIGHT | wxBOTTOM, 10);
	couplingBox_->Add(new wxStaticText(
		panel_, wxID_ANY, _("Spin-spin couplings of the selected atoms (Fermi contact only)")));
	couplingList_ = new wxListBox(panel_, wxID_ANY, wxDefaultPosition, wxSize(-1, 150));
	couplingBox_->Add(couplingList_, 0, wxEXPAND | wxTOP, 5);

	wxBoxSizer * frameSizer = new wxBoxSizer(wxVERTICAL);
	frameSizer->Add(panel_, 1, wxEXPAND);
	SetSizer(frameSizer);

	spectrumChoice_->Bind(wxEVT_CHOICE, &SpectraDialog::OnSpectrumChoice, this);
	axisChoice_->Bind(wxEVT_CHOICE, &SpectraDialog::OnAxisOrWidth, this);
	fwhmText_->Bind(wxEVT_TEXT, &SpectraDialog::OnAxisOrWidth, this);
	elementChoice_->Bind(wxEVT_CHOICE, &SpectraDialog::OnElementChoice, this);
	widthText_->Bind(wxEVT_TEXT, &SpectraDialog::OnNmrSettings, this);
	referenceText_->Bind(wxEVT_TEXT, &SpectraDialog::OnNmrSettings, this);
	list_->Bind(wxEVT_LISTBOX, &SpectraDialog::OnListSelected, this);
	graph_->Bind(static_cast<wxEventTypeTag<wxCommandEvent>>(wxEVT_GRAPH_CLICK),
				 &SpectraDialog::OnGraphClick, this);
}

void SpectraDialog::UpdateWindowTitle() { SetTitle(parent_->GetTitle() + wxT(" ") + _("Spectra")); }

const Frame & SpectraDialog::CurrentFrame() const {
	return *parent_->GetData()->GetCurrentFramePtr();
}

SpectraDialog::Kind SpectraDialog::CurrentKind() const {
	const int chosen = spectrumChoice_->GetSelection();
	return chosen >= 0 && chosen < static_cast<int>(kinds_.size()) ? kinds_[chosen] : Kind::UvVis;
}

int SpectraDialog::CurrentElement() const {
	const int chosen = elementChoice_->GetSelection();
	return chosen >= 0 && chosen < static_cast<int>(elements_.size()) ? elements_[chosen] : 0;
}

wxString SpectraDialog::AtomName(long atom) const {
	return AtomLabel(parent_->GetPrefs(), CurrentFrame().GetAtomType(atom) - 1) +
		   wxString::Format(wxT("%ld"), atom + 1);
}

void SpectraDialog::FrameChanged() {
	const Frame & frame = CurrentFrame();
	const mmp::SpectrumData & data = frame.GetSpectrumData();

	const Kind before = CurrentKind();
	kinds_.clear();
	spectrumChoice_->Clear();
	if (!data.states.empty()) {
		kinds_.push_back(Kind::UvVis);
		spectrumChoice_->Append(_("UV-vis"));
	}
	if (!data.shieldings.empty() || !data.couplings.empty()) {
		kinds_.push_back(Kind::Nmr);
		spectrumChoice_->Append(_("NMR"));
	}
	if (!kinds_.empty()) {
		const auto found = std::find(kinds_.begin(), kinds_.end(), before);
		spectrumChoice_->SetSelection(
			found == kinds_.end() ? 0 : static_cast<int>(found - kinds_.begin()));
	}

	const int element = CurrentElement();
	elements_.clear();
	for (long i = 0; i < frame.GetNumAtoms(); i++) elements_.push_back(frame.GetAtomType(i));
	std::sort(elements_.begin(), elements_.end());
	elements_.erase(std::unique(elements_.begin(), elements_.end()), elements_.end());
	elementChoice_->Clear();
	for (int z : elements_) elementChoice_->Append(AtomLabel(parent_->GetPrefs(), z - 1));
	if (!elements_.empty()) {
		// The element that was shown, else hydrogen, else the lightest.
		auto found = std::find(elements_.begin(), elements_.end(), element);
		if (found == elements_.end()) found = elements_.begin();
		elementChoice_->SetSelection(static_cast<int>(found - elements_.begin()));
	}
	ShowElementSettings();
	Rebuild();
}

void SpectraDialog::ShowElementSettings() {
	const int element = CurrentElement();
	const auto width = widths_.find(element);
	widthText_->ChangeValue(width != widths_.end() ? width->second
												   : wxString(DefaultWidth(element)));
	const auto reference = references_.find(element);
	referenceText_->ChangeValue(reference != references_.end() ? reference->second : wxString());
}

void SpectraDialog::Rebuild() {
	const Frame & frame = CurrentFrame();
	const int row = list_->GetSelection();
	const int rows = static_cast<int>(list_->GetCount());
	list_->Clear();
	couplingList_->Clear();
	graph_->reset();
	lines_.clear();
	stickOfRow_.clear();
	rowOfStick_.clear();
	note_->SetLabel(wxEmptyString);

	const bool any = !kinds_.empty();
	const bool uv = any && CurrentKind() == Kind::UvVis;
	const bool nmr = any && CurrentKind() == Kind::Nmr;
	wxSizer * outer = panel_->GetSizer();
	spectrumChoice_->Enable(any);
	wxSizer * controls = spectrumChoice_->GetContainingSizer();
	controls->Show(uvControls_, uv, true);
	controls->Show(nmrControls_, nmr, true);
	outer->Show(couplingBox_, nmr && !frame.GetSpectrumData().couplings.empty(), true);

	if (uv) {
		RebuildUvVis(frame.GetSpectrumData());
		if (row >= 0 && rows == static_cast<int>(list_->GetCount())) HighlightRow(row);
	} else if (nmr) {
		RebuildNmr(frame);
		SelectionChanged();
	} else {
		note_->SetLabel(_("This frame has no spectrum data."));
	}
	UpdateHalos();
	note_->Show(!note_->GetLabel().empty());
	panel_->Layout();
	const wxSize needed = GetSizer()->ComputeFittingWindowSize(this);
	wxSize size = GetSize();
	size.IncTo(needed);
	if (size != GetSize()) SetSize(size);
	graph_->Refresh();
}

void SpectraDialog::Plot(const std::vector<mmp::PlotPoint> & curve,
						 const std::vector<mmp::PlotPoint> & sticks) {
	double top = 0.0;
	for (const std::vector<mmp::PlotPoint> * points : {&curve, &sticks}) {
		std::vector<double> x;
		YSet y;
		for (const mmp::PlotPoint & point : *points) {
			x.push_back(point.x);
			y.push_back(std::make_pair(static_cast<int>(y.size()), point.y));
			top = std::max(top, point.y);
		}
		// Nothing is selected until the user picks a row or a stick.
		const int set = graph_->addXSet(x, false);
		graph_->addYSet(y, set, MG_AXIS_Y1, points == &curve ? MG_STYLE_LINE : MG_STYLE_BAR,
						*wxBLACK);
	}
	graph_->setYAxisMin(MG_AXIS_Y1, 0.0);
	graph_->setYAxisMax(MG_AXIS_Y1, top > 0.0 ? 1.08 * top : 1.0);
	graph_->setXTickLabels(true);
}

void SpectraDialog::RebuildUvVis(const mmp::SpectrumData & data) {
	const bool nanometres = axisChoice_->GetSelection() == 1;
	const std::optional<double> entered = Value(fwhmText_->GetValue());
	const double fwhm = entered && *entered > 0.0 ? *entered : 0.0;
	if (!(fwhm > 0.0)) note_->SetLabel(_("The FWHM must be a positive number."));

	std::vector<std::pair<double, int>> order; // x of a stick, its row
	std::vector<mmp::PlotPoint> sticks;
	for (const mmp::ElectronicState & state : data.states) {
		const double wavelength = mmp::ElectronVoltsToNanometres(state.energyEv);
		wxString entry = wxString::Format(wxT("%ld  "), state.number);
		entry += wxString::FromUTF8(state.spin.c_str());
		entry += wxString::Format(wxT("  %.3f eV  %.1f nm  f = %.4f"), state.energyEv, wavelength,
								  state.oscillatorStrength);
		if (state.oscillatorStrength < mmp::kDarkStrength) entry += wxT("  (dark)");
		const int row = static_cast<int>(list_->Append(entry));
		stickOfRow_.push_back(-1);
		if (state.energyEv > 0.0) order.emplace_back(nanometres ? wavelength : state.energyEv, row);
	}
	std::sort(order.begin(), order.end());
	for (const auto & [x, row] : order) {
		const double strength = data.states[static_cast<std::size_t>(row)].oscillatorStrength;
		stickOfRow_[static_cast<std::size_t>(row)] = static_cast<int>(sticks.size());
		rowOfStick_.push_back(row);
		sticks.push_back({x, mmp::PeakAbsorptivity(strength, fwhm)});
	}

	const std::vector<mmp::PlotPoint> curve = mmp::AbsorptionCurve(
		data.states, fwhm,
		nanometres ? mmp::EnergyAxis::Nanometres : mmp::EnergyAxis::ElectronVolts, kCurvePoints);
	if (curve.empty()) {
		// No plot, so no stick a row could highlight.
		stickOfRow_.assign(stickOfRow_.size(), -1);
		rowOfStick_.clear();
		return;
	}
	Plot(curve, sticks);
	graph_->setXAxisMin(curve.front().x);
	graph_->setXAxisMax(curve.back().x);
	graph_->setPrecision(0);
	graph_->setAxisLabel(MG_AXIS_X, nanometres ? _("Wavelength (nm)") : _("Energy (eV)"));
	graph_->setAxisLabel(MG_AXIS_Y1, _("Molar absorptivity (L/(mol cm))"));
}

void SpectraDialog::RebuildNmr(const Frame & frame) {
	const mmp::SpectrumData & data = frame.GetSpectrumData();
	const int element = CurrentElement();
	std::vector<int> elements;
	for (long i = 0; i < frame.GetNumAtoms(); i++) elements.push_back(frame.GetAtomType(i));

	if (data.shieldings.empty()) {
		// Couplings without shieldings: the atoms to pick, and nothing to plot.
		for (std::size_t i = 0; i < elements.size(); i++) {
			if (elements[i] != element) continue;
			lines_.push_back({0.0, {static_cast<long>(i)}});
			list_->Append(AtomName(static_cast<long>(i)));
		}
		stickOfRow_.assign(lines_.size(), -1);
		note_->SetLabel(_("The file has no shieldings."));
		return;
	}

	const std::optional<double> reference = Value(referenceText_->GetValue());
	lines_ = mmp::NmrLines(data.shieldings, elements, element);
	stickOfRow_.assign(lines_.size(), -1);
	std::vector<std::pair<double, int>> order; // x of a stick, its row
	for (std::size_t row = 0; row < lines_.size(); row++) {
		const mmp::NmrLine & line = lines_[row];
		wxString atoms;
		for (long atom : line.atoms) atoms += wxT(" ") + AtomName(atom);
		const double x =
			reference ? mmp::ChemicalShift(*reference, line.shielding) : line.shielding;
		wxString entry = wxString::Format(wxT("%.2f ppm"), x);
		if (reference) entry += wxString::Format(wxT("  (shielding %.2f)"), line.shielding);
		entry += wxString::Format(wxT("  %zu x:"), line.atoms.size()) + atoms;
		list_->Append(entry);
		order.emplace_back(x, static_cast<int>(row));
	}
	std::sort(order.begin(), order.end());
	std::vector<mmp::PlotPoint> sticks;
	for (const auto & [x, row] : order) {
		stickOfRow_[static_cast<std::size_t>(row)] = static_cast<int>(sticks.size());
		rowOfStick_.push_back(row);
		sticks.push_back(
			{x, static_cast<double>(lines_[static_cast<std::size_t>(row)].atoms.size())});
	}
	if (sticks.empty()) return;

	const std::optional<double> entered = Value(widthText_->GetValue());
	const double width = entered && *entered > 0.0 ? *entered : 0.0;
	if (!(width > 0.0)) note_->SetLabel(_("The width must be a positive number."));
	const double span = sticks.back().x - sticks.front().x;
	const double margin = std::max({0.1 * span, 8.0 * width, 0.1});
	const mmp::PlotRange range = {sticks.front().x - margin, sticks.back().x + margin};
	Plot(mmp::LorentzianCurve(sticks, width, range, kCurvePoints), sticks);
	graph_->setXAxisMin(range.from);
	graph_->setXAxisMax(range.to);
	// Spectroscopists draw the shift growing to the left, so the shielding grows to the right.
	graph_->setXReversed(reference.has_value());
	graph_->setPrecision(0);
	// A whole number at the top of the axis, above the highest stick.
	std::size_t most = 0;
	for (const mmp::NmrLine & line : lines_) most = std::max(most, line.atoms.size());
	graph_->setYAxisMax(MG_AXIS_Y1, static_cast<double>(most + 1));
	graph_->setAxisLabel(MG_AXIS_X, reference ? _("Chemical shift (ppm)") : _("Shielding (ppm)"));
	graph_->setAxisLabel(MG_AXIS_Y1, _("Number of atoms"));
}

void SpectraDialog::HighlightRow(int row) {
	if (row < 0 || row >= static_cast<int>(stickOfRow_.size())) {
		list_->SetSelection(wxNOT_FOUND);
		if (!rowOfStick_.empty()) graph_->clearSelection(kStickSet);
		return;
	}
	list_->SetSelection(row);
	if (rowOfStick_.empty()) return;
	const int stick = stickOfRow_[static_cast<std::size_t>(row)];
	if (stick >= 0)
		graph_->setSelection(kStickSet, stick);
	else
		graph_->clearSelection(kStickSet);
}

void SpectraDialog::SelectionChanged() {
	if (kinds_.empty() || CurrentKind() != Kind::Nmr) return;
	const Frame & frame = CurrentFrame();
	std::vector<long> selected;
	for (long i = 0; i < frame.GetNumAtoms(); i++)
		if (frame.GetAtomSelection(i)) selected.push_back(i);
	// The line whose atoms are the selection is highlighted.
	const auto line = std::find_if(lines_.begin(), lines_.end(),
								   [&selected](const auto & l) { return l.atoms == selected; });
	HighlightRow(line == lines_.end() ? -1 : static_cast<int>(line - lines_.begin()));
	UpdateHalos();
	ShowCouplings();
}

void SpectraDialog::UpdateHalos() {
	const int row = list_->GetSelection();
	// Only an NMR spectrum has lines_.
	const bool line = row >= 0 && row < static_cast<int>(lines_.size());
	parent_->ShowAtomHalos(line ? lines_[static_cast<std::size_t>(row)].atoms
								: std::vector<long>());
}

void SpectraDialog::ShowCouplings() {
	couplingList_->Clear();
	const Frame & frame = CurrentFrame();
	const mmp::SpectrumData & data = frame.GetSpectrumData();
	if (data.couplings.empty()) return;
	const long atoms = frame.GetNumAtoms();
	std::vector<long> selected;
	for (long i = 0; i < atoms; i++)
		if (frame.GetAtomSelection(i)) selected.push_back(i);
	if (selected.empty()) {
		couplingList_->Append(_("Select a line or atoms to list their couplings."));
		return;
	}
	if (selected.size() * static_cast<std::size_t>(atoms) > kMaxCouplingRows) {
		couplingList_->Append(_("Too many atoms are selected to list their couplings."));
		return;
	}
	auto isotope = [&data](long atom) {
		return data.isotopes.empty()
				   ? wxString()
				   : wxString::FromUTF8(data.isotopes[static_cast<std::size_t>(atom)].c_str());
	};
	auto coupling = [&data, atoms](long a, long b) {
		return data.couplings[static_cast<std::size_t>(a * atoms + b)];
	};
	wxArrayString rows;
	for (long a : selected) {
		std::vector<long> partners;
		for (long b = 0; b < atoms; b++) {
			// A pair of selected atoms is listed once; without an isotope there is no value.
			if (b == a || (b < a && frame.GetAtomSelection(b))) continue;
			if (!data.isotopes.empty() && (isotope(a).empty() || isotope(b).empty())) continue;
			partners.push_back(b);
		}
		std::stable_sort(partners.begin(), partners.end(), [&coupling, a](long x, long y) {
			return std::fabs(coupling(a, x)) > std::fabs(coupling(a, y));
		});
		for (long b : partners) {
			wxString row = AtomName(a) + wxT(" - ") + AtomName(b) +
						   wxString::Format(wxT("    %.2f Hz"), coupling(a, b));
			if (!data.isotopes.empty())
				row += wxT("    (") + isotope(a) + wxT(", ") + isotope(b) + wxT(")");
			rows.Add(row);
		}
	}
	if (!rows.IsEmpty()) couplingList_->Append(rows);
}

void SpectraDialog::SelectLine(int row) {
	if (row < 0 || row >= static_cast<int>(lines_.size())) return;
	Frame * frame = parent_->GetData()->GetCurrentFramePtr();
	const std::vector<long> atoms = lines_[static_cast<std::size_t>(row)].atoms;
	frame->resetAllSelectState();
	for (long atom : atoms)
		if (atom < frame->GetNumAtoms()) frame->SetAtomSelection(atom, true);
	parent_->SetHighliteMode(true);
	parent_->SelectionChanged(true); // calls SelectionChanged() here too
	parent_->UpdateModelDisplay();
}

void SpectraDialog::OnListSelected(wxCommandEvent & WXUNUSED(event)) {
	const int row = list_->GetSelection();
	if (CurrentKind() == Kind::Nmr)
		SelectLine(row);
	else
		HighlightRow(row);
}

void SpectraDialog::OnGraphClick(wxCommandEvent & WXUNUSED(event)) {
	if (rowOfStick_.empty()) return;
	const int stick = graph_->getSelection(kStickSet);
	if (stick < 0 || stick >= static_cast<int>(rowOfStick_.size())) return;
	const int row = rowOfStick_[static_cast<std::size_t>(stick)];
	if (CurrentKind() == Kind::Nmr)
		SelectLine(row);
	else
		HighlightRow(row);
}

void SpectraDialog::OnSpectrumChoice(wxCommandEvent & WXUNUSED(event)) {
	list_->SetSelection(wxNOT_FOUND);
	Rebuild();
}

void SpectraDialog::OnAxisOrWidth(wxCommandEvent & WXUNUSED(event)) { Rebuild(); }

void SpectraDialog::OnElementChoice(wxCommandEvent & WXUNUSED(event)) {
	ShowElementSettings();
	Rebuild();
}

void SpectraDialog::OnNmrSettings(wxCommandEvent & WXUNUSED(event)) {
	widths_[CurrentElement()] = widthText_->GetValue();
	references_[CurrentElement()] = referenceText_->GetValue();
	Rebuild();
}

void SpectraDialog::OnCopy(wxCommandEvent & WXUNUSED(event)) {
	int width = 0;
	int height = 0;
	graph_->GetClientSize(&width, &height);
	wxBitmap image(width, height);
	wxMemoryDC dc;
	dc.SelectObject(image);
	graph_->draw(dc, false);
	dc.SelectObject(wxNullBitmap);
	if (wxTheClipboard->Open()) {
		wxTheClipboard->SetData(new wxBitmapDataObject(image)); // takes ownership
		wxTheClipboard->Close();
	}
}

void SpectraDialog::OnClose(wxCommandEvent & WXUNUSED(event)) { parent_->CloseSpectraWindow(); }

void SpectraDialog::OnCloseWindow(wxCloseEvent & WXUNUSED(event)) { parent_->CloseSpectraWindow(); }
