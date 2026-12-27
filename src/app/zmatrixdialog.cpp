#include "Globals.h"
#include "mmp_gl.h"

#include "wx/wxprec.h"

#include "wx/wx.h"

#include "Frame.h"
#include "GlobalExceptions.h"
#include "Internals.h"
#include "MolDisplayWin.h"
#include "MoleculeData.h"
#include "Scene.h"
#include "WxCoreConvert.h"
#include "zmatrixdialog.h"

#include <wx/clipbrd.h>
#include <wx/grid.h>

#include <algorithm>
#include <cmath>
#include <initializer_list>
#include <memory>
#include <utility>

namespace {

const int kColumns = 7;
const int kLastElement = 103;
/// Atoms named in the warning; the rest are only counted.
const std::size_t kNamedAtoms = 6;
const int kTextWidth = 620;

/// Of the bond, angle and dihedral atoms, in the table and around the atoms.
const std::array<wxColour, 3> & PartColors() {
	static const std::array<wxColour, 3> colors = {wxColour(15, 139, 141), wxColour(214, 110, 20),
												   wxColour(139, 92, 200)};
	return colors;
}

SceneColor ToScene(const wxColour & color) {
	return SceneColor{static_cast<float>(color.Red()) / 255.0f,
					  static_cast<float>(color.Green()) / 255.0f,
					  static_cast<float>(color.Blue()) / 255.0f, 1.0f};
}

/// Column 0 is the atom; then each part has its reference atom and its value.
int PartOf(int column) { return (column - 1) / 2; }
bool IsReference(int column) { return column % 2 == 1; }

wxString ValueText(double value, int part) {
	const wxString text = wxString::Format(part == 0 ? wxT("%.4f") : wxT("%.2f"), value);
	return text == wxT("-0.00") ? wxString(wxT("0.00")) : text;
}

/// Between -180 and 180 degrees.
double Wrapped(double degrees) { return std::remainder(degrees, 360.0); }

/// Tints the cells of a selected row, so that the text keeps the color of its part with and
/// without the focus.
class CellRenderer : public wxGridCellStringRenderer {
public:
	void Draw(wxGrid & grid, wxGridCellAttr & attribute, wxDC & dc, const wxRect & rect, int row,
			  int column, bool isSelected) override {
		wxColour background = attribute.GetBackgroundColour();
		if (isSelected) {
			const wxColour highlight = wxSystemSettings::GetColour(wxSYS_COLOUR_HIGHLIGHT);
			const auto tint = [](unsigned char base, unsigned char color) {
				return wxColour::AlphaBlend(color, base, 0.25);
			};
			background.Set(tint(background.Red(), highlight.Red()),
						   tint(background.Green(), highlight.Green()),
						   tint(background.Blue(), highlight.Blue()));
		}
		dc.SetPen(*wxTRANSPARENT_PEN);
		dc.SetBrush(wxBrush(background));
		dc.DrawRectangle(rect);
		int horizontal = wxALIGN_LEFT, vertical = wxALIGN_CENTRE;
		attribute.GetAlignment(&horizontal, &vertical);
		wxRect inner = rect;
		inner.Deflate(3, 1);
		dc.SetBackgroundMode(wxBRUSHSTYLE_TRANSPARENT);
		dc.SetTextForeground(attribute.GetTextColour());
		dc.SetFont(attribute.GetFont());
		grid.DrawTextRectangle(dc, grid.GetCellValue(row, column), inner, horizontal, vertical);
	}
	wxGridCellRenderer * Clone() const override { return new CellRenderer; }
};

/// Asks for a z-matrix as text and reads it.
class PasteDialog : public wxDialog {
public:
	PasteDialog(wxWindow * parent, WinPrefs & prefs)
		: wxDialog(parent, wxID_ANY, _("Paste Z-Matrix"), wxDefaultPosition, wxDefaultSize,
				   wxDEFAULT_DIALOG_STYLE | wxRESIZE_BORDER),
		  prefs_(prefs) {
		wxBoxSizer * sizer = new wxBoxSizer(wxVERTICAL);
		sizer->Add(new wxStaticText(this, wxID_ANY,
									_("A z-matrix as in a GAMESS or Gaussian input, with its "
									  "variables if it has any:")),
				   0, wxALL, 10);
		text_ = new wxTextCtrl(this, wxID_ANY, wxEmptyString, wxDefaultPosition, wxSize(480, 300),
							   wxTE_MULTILINE | wxTE_DONTWRAP);
		text_->SetFont(
			wxFont(wxFontInfo(wxNORMAL_FONT->GetPointSize()).Family(wxFONTFAMILY_TELETYPE)));
		sizer->Add(text_, 1, wxEXPAND | wxLEFT | wxRIGHT, 10);
		error_ = new wxStaticText(this, wxID_ANY, wxEmptyString);
		sizer->Add(error_, 0, wxEXPAND | wxALL, 10);
		sizer->Add(CreateButtonSizer(wxOK | wxCANCEL), 0, wxEXPAND | wxLEFT | wxRIGHT | wxBOTTOM,
				   10);
		SetSizerAndFit(sizer);
		if (wxTheClipboard->Open()) {
			wxTextDataObject clipboard;
			if (wxTheClipboard->IsSupported(wxDF_UNICODETEXT) && wxTheClipboard->GetData(clipboard))
				text_->ChangeValue(clipboard.GetText());
			wxTheClipboard->Close();
		}
		Bind(wxEVT_BUTTON, &PasteDialog::OnOK, this, wxID_OK);
		CentreOnParent();
	}

	/// What was read, once ShowModal returned wxID_OK.
	const MoleculeData & Read() const { return *read_; }
	/// The frame the z-matrix is for; without it any is accepted.
	void SetTarget(const MoleculeData & target) { target_ = &target; }

private:
	void OnOK(wxCommandEvent & WXUNUSED(event)) {
		try {
			read_ = mmp::ReadZMatrixText(ToStd(text_->GetValue()), prefs_);
		} catch (const mmp::Error & error) {
			ShowError(wxString::FromUTF8(error.what()));
			return;
		}
		if (target_ && !mmp::CanApplyZMatrix(*target_, *read_)) {
			ShowError(_("These are not the atoms of this molecule. To start another one, use "
						"File > New and paste it in the Z-Matrix window there."));
			return;
		}
		EndModal(wxID_OK);
	}
	void ShowError(const wxString & text) {
		error_->SetLabel(text);
		error_->Wrap(text_->GetSize().GetWidth());
		GetSizer()->SetSizeHints(this);
		Layout();
	}

	WinPrefs & prefs_;
	const MoleculeData * target_ = nullptr;
	wxTextCtrl * text_ = nullptr;
	wxStaticText * error_ = nullptr;
	std::unique_ptr<MoleculeData> read_;
};

} // namespace

class ZMatrixDialog::Table : public wxGridTableBase {
public:
	explicit Table(ZMatrixDialog & owner) : owner_(owner) {
		for (std::size_t i = 0; i < attributes_.size(); i++) {
			attributes_[i] = new wxGridCellAttr;
			attributes_[i]->SetAlignment(i ? wxALIGN_RIGHT : wxALIGN_LEFT, wxALIGN_CENTRE);
			attributes_[i]->SetRenderer(new CellRenderer); // the attribute owns it
			if (i) attributes_[i]->SetTextColour(PartColors()[i - 1]);
		}
		empty_ = new wxGridCellAttr;
		empty_->SetReadOnly();
		empty_->SetRenderer(new CellRenderer);
	}

	/// Tells the grid of rows that came or went.
	void SetRows(int rows) {
		const int before = std::exchange(rows_, rows);
		if (!GetView() || before == rows) return;
		wxGridTableMessage message =
			rows > before
				? wxGridTableMessage(this, wxGRIDTABLE_NOTIFY_ROWS_APPENDED, rows - before)
				: wxGridTableMessage(this, wxGRIDTABLE_NOTIFY_ROWS_DELETED, rows, before - rows);
		GetView()->ProcessTableMessage(message);
	}

	int GetNumberRows() override { return rows_; }
	int GetNumberCols() override { return kColumns; }
	wxString GetValue(int row, int column) override { return owner_.CellText(row, column); }
	void SetValue(int row, int column, const wxString & text) override {
		// The row may be gone when the editor closes, after an undo
		if (row < rows_ && text != GetValue(row, column)) owner_.EditCell(row, column, text);
	}
	wxString GetRowLabelValue(int row) override { return wxString::Format(wxT("%d"), row + 1); }
	wxString GetColLabelValue(int column) override {
		const wxString labels[kColumns] = {_("Atom"),       _("Bonded to"), _("Length"),
										   _("Angle with"), _("Angle"),     _("Dihedral with"),
										   _("Dihedral")};
		return labels[column];
	}
	wxGridCellAttr * GetAttr(int row, int column, wxGridCellAttr::wxAttrKind) override {
		const bool used = column == 0 || PartOf(column) < mmp::ReferenceCount(row);
		const std::size_t kind = column ? static_cast<std::size_t>(PartOf(column)) + 1 : 0;
		wxGridCellAttr * attribute = used ? attributes_[kind].get() : empty_.get();
		attribute->IncRef(); // the grid releases it
		return attribute;
	}

private:
	ZMatrixDialog & owner_;
	int rows_ = 0;
	std::array<wxGridCellAttrPtr, 4> attributes_;
	wxGridCellAttrPtr empty_;
};

ZMatrixDialog::ZMatrixDialog(MolDisplayWin * parent)
	: wxFrame(parent, wxID_ANY, _("Z-Matrix"), wxDefaultPosition, wxDefaultSize,
			  wxCAPTION | wxRESIZE_BORDER | wxSYSTEM_MENU | wxCLOSE_BOX),
	  parent_(parent) {
	CreateMenus();
	CreateControls();
	Bind(wxEVT_CLOSE_WINDOW, &ZMatrixDialog::OnCloseWindow, this);
	UpdateWindowTitle();
	parent_->StopAnimations(); // the z-matrix is that of the atoms at rest
	FrameChanged();
	Fit();
	Centre();
}

void ZMatrixDialog::CreateMenus() {
	wxMenuBar * menuBar = new wxMenuBar;
	wxMenu * file = new wxMenu;
	file->Append(wxID_NEW, _("&New\tCtrl+N"));
	file->Append(wxID_OPEN, _("&Open ...\tCtrl+O"));
	file->Append(wxID_CLOSE, _("&Close Window\tCtrl+W"));
	file->AppendSeparator();
	file->Append(wxID_EXIT, _("&Quit\tCtrl+Q"));
	menuBar->Append(file, _("&File"));
	wxMenu * edit = new wxMenu;
	edit->Append(wxID_UNDO, _("&Undo\tCtrl+Z"));
	edit->Append(wxID_REDO, _("&Redo\tCtrl+Shift+Z"));
	edit->AppendSeparator();
	edit->Append(wxID_PREFERENCES, _("Global Pr&eferences"));
	menuBar->Append(edit, _("&Edit"));
	wxMenu * window = new wxMenu;
	window->Append(MMP_MOLECULEDISPLAYWINDOW, _("&Molecule Display"));
	window->Append(MMP_COORDSWINDOW, _("&Coordinates"));
	window->Append(MMP_BONDSWINDOW, _("&Bonds"));
	window->Append(MMP_INPUTBUILDERWINDOW, _("&Input Builder"));
	menuBar->Append(window, _("&Subwindow"));
	SetMenuBar(menuBar);

	Bind(wxEVT_MENU, &ZMatrixDialog::OnClose, this, wxID_CLOSE);
}

void ZMatrixDialog::CreateControls() {
	panel_ = new wxPanel(this);
	wxBoxSizer * outer = new wxBoxSizer(wxVERTICAL);
	panel_->SetSizer(outer);
	CreateAddControls(outer);

	grid_ = new wxGrid(panel_, wxID_ANY, wxDefaultPosition, wxSize(kTextWidth, 280));
	table_ = new Table(*this);
	grid_->SetTable(table_, true, wxGrid::wxGridSelectRows);
	grid_->HideRowLabels();
	grid_->DisableDragRowSize();
	for (int column = 0; column < kColumns; column++)
		grid_->SetColSize(column, column == 0 ? 78 : IsReference(column) ? 125 : 97);
	outer->Add(grid_, 1, wxEXPAND | wxALL, 6);
	grid_->Bind(wxEVT_GRID_SELECT_CELL, [this](wxGridEvent & event) {
		event.Skip();
		OnGridSelection();
	});
	grid_->Bind(wxEVT_GRID_RANGE_SELECTED, [this](wxGridRangeSelectEvent & event) {
		event.Skip();
		OnGridSelection();
	});

	CreateTurnControls(outer);

	wxBoxSizer * actions = new wxBoxSizer(wxHORIZONTAL);
	chooseButton_ = new wxButton(panel_, wxID_ANY, _("Choose References from Bonds"));
	chooseButton_->SetToolTip(_("Place each atom from the ones it is bonded to, so that turning "
								"one atom about a bond turns its whole group. No atom moves"));
	wxButton * paste = new wxButton(panel_, wxID_ANY, _("Paste Z-Matrix..."));
	copyButton_ = new wxButton(panel_, wxID_ANY, _("Copy as GAMESS"));
	copyButton_->SetToolTip(_("Copy the z-matrix as in the $DATA group of a GAMESS input"));
	for (wxButton * button : {chooseButton_, paste, copyButton_})
		actions->Add(button, 0, wxRIGHT, 8);
	outer->Add(actions, 0, wxLEFT | wxRIGHT | wxTOP, 8);
	chooseButton_->Bind(wxEVT_BUTTON, &ZMatrixDialog::OnChooseReferences, this);
	paste->Bind(wxEVT_BUTTON, &ZMatrixDialog::OnPaste, this);
	copyButton_->Bind(wxEVT_BUTTON, &ZMatrixDialog::OnCopy, this);

	summary_ = new wxStaticText(panel_, wxID_ANY, wxEmptyString);
	outer->Add(summary_, 0, wxLEFT | wxRIGHT | wxTOP, 10);
	// Two lines high, so that a message does not move what is above it
	message_ = new wxStaticText(panel_, wxID_ANY, wxEmptyString, wxDefaultPosition,
								wxSize(kTextWidth, 2 * GetCharHeight() + 4), wxST_NO_AUTORESIZE);
	outer->Add(message_, 0, wxEXPAND | wxLEFT | wxRIGHT | wxTOP | wxBOTTOM, 10);

	wxBoxSizer * frameSizer = new wxBoxSizer(wxVERTICAL);
	frameSizer->Add(panel_, 1, wxEXPAND);
	SetSizer(frameSizer);
}

void ZMatrixDialog::CreateAddControls(wxSizer * sizer) {
	wxStaticBoxSizer * box = new wxStaticBoxSizer(wxVERTICAL, panel_, _("Add an atom"));
	sizer->Add(box, 0, wxEXPAND | wxLEFT | wxRIGHT | wxTOP, 6);
	wxWindow * parent = box->GetStaticBox();
	const auto label = [parent](const wxString & text) {
		return new wxStaticText(parent, wxID_ANY, text);
	};

	wxBoxSizer * top = new wxBoxSizer(wxHORIZONTAL);
	box->Add(top, 0, wxEXPAND | wxALL, 4);
	const wxString common[] = {wxT("H"), wxT("C"), wxT("N"),  wxT("O"),  wxT("F"),
							   wxT("P"), wxT("S"), wxT("Cl"), wxT("Br"), wxT("I")};
	elementBox_ = new wxComboBox(parent, wxID_ANY, wxT("C"), wxDefaultPosition, wxSize(90, -1),
								 WXSIZEOF(common), common);
	elementBox_->SetToolTip(_("The element: a symbol or an atomic number"));
	top->Add(label(_("Element")), 0, wxALIGN_CENTER_VERTICAL | wxRIGHT, 8);
	top->Add(elementBox_, 0, wxRIGHT, 12);
	top->Add(label(_("Select the atom to add it to, here or in the molecule window.")), 1,
			 wxALIGN_CENTER_VERTICAL);

	wxBoxSizer * places = new wxBoxSizer(wxHORIZONTAL);
	box->Add(places, 0, wxEXPAND | wxALL, 4);
	const wxString names[] = {_("Bonded to"), _("angle with"), _("dihedral with")};
	const wxString tips[] = {_("Length in Angstrom"), _("Angle in degrees"),
							 _("Dihedral angle in degrees")};
	for (std::size_t part = 0; part < 3; part++) {
		wxStaticText * name = label(names[part]);
		name->SetForegroundColour(PartColors()[part]);
		referenceTexts_[part] = new wxTextCtrl(parent, wxID_ANY, wxEmptyString, wxDefaultPosition,
											   wxSize(56, -1), wxTE_PROCESS_ENTER);
		referenceTexts_[part]->SetToolTip(_("An atom: its number, with or without its symbol. "
											"Shift-click up to three atoms to fill in all three"));
		valueTexts_[part] = new wxTextCtrl(parent, wxID_ANY, wxEmptyString, wxDefaultPosition,
										   wxSize(76, -1), wxTE_PROCESS_ENTER);
		valueTexts_[part]->SetToolTip(tips[part]);
		places->Add(name, 0, wxALIGN_CENTER_VERTICAL | wxRIGHT, 4);
		places->Add(referenceTexts_[part], 0, wxRIGHT, 2);
		places->Add(valueTexts_[part], 0, wxRIGHT, 8);
		referenceTexts_[part]->Bind(wxEVT_TEXT_ENTER, &ZMatrixDialog::OnAdd, this);
		valueTexts_[part]->Bind(wxEVT_TEXT_ENTER, &ZMatrixDialog::OnAdd, this);
	}
	addButton_ = new wxButton(parent, wxID_ANY, _("Add Atom"));
	places->AddStretchSpacer();
	places->Add(addButton_);

	addButton_->Bind(wxEVT_BUTTON, &ZMatrixDialog::OnAdd, this);
	elementBox_->Bind(wxEVT_TEXT, &ZMatrixDialog::OnElement, this);
	elementBox_->Bind(wxEVT_COMBOBOX, &ZMatrixDialog::OnElement, this);
}

void ZMatrixDialog::CreateTurnControls(wxSizer * sizer) {
	wxBoxSizer * row = new wxBoxSizer(wxHORIZONTAL);
	sizer->Add(row, 0, wxEXPAND | wxLEFT | wxRIGHT, 8);
	turnLabel_ = new wxStaticText(panel_, wxID_ANY, wxEmptyString, wxDefaultPosition,
								  wxSize(200, -1), wxST_NO_AUTORESIZE);
	turnSlider_ = new wxSlider(panel_, wxID_ANY, 0, -180, 180);
	turnText_ = new wxTextCtrl(panel_, wxID_ANY, wxEmptyString, wxDefaultPosition, wxSize(76, -1),
							   wxTE_PROCESS_ENTER);
	row->Add(turnLabel_, 0, wxALIGN_CENTER_VERTICAL | wxRIGHT, 8);
	row->Add(turnSlider_, 1, wxALIGN_CENTER_VERTICAL | wxRIGHT, 8);
	row->Add(turnText_, 0, wxALIGN_CENTER_VERTICAL);
	turnSlider_->Bind(wxEVT_SLIDER, &ZMatrixDialog::OnSlider, this);
	turnSlider_->Bind(wxEVT_SCROLL_CHANGED, &ZMatrixDialog::OnSliderDone, this);
	turnText_->Bind(wxEVT_TEXT_ENTER, &ZMatrixDialog::OnTurnText, this);
}

wxString ZMatrixDialog::AtomName(long atom) const {
	const Frame & frame = *parent_->GetData()->GetCurrentFramePtr();
	return AtomLabel(parent_->GetPrefs(), frame.GetAtomType(atom) - 1) +
		   wxString::Format(wxT("%ld"), atom + 1);
}

std::optional<long> ZMatrixDialog::ParseAtom(const wxString & text) const {
	const Frame & frame = *parent_->GetData()->GetCurrentFramePtr();
	wxString digits = text;
	digits.Trim(true).Trim(false);
	wxString symbol;
	while (!digits.empty() && !wxIsdigit(digits[0])) {
		symbol += digits[0];
		digits.erase(0, 1);
	}
	long number = 0;
	if (!digits.ToLong(&number) || number < 1 || number > frame.GetNumAtoms()) return std::nullopt;
	if (!symbol.empty() && !AtomName(number - 1).IsSameAs(symbol + digits, false))
		return std::nullopt;
	return number - 1;
}

std::optional<int> ZMatrixDialog::ParseElement(const wxString & text) const {
	wxString entry = text;
	entry.Trim(true).Trim(false);
	long number = 0;
	if (entry.ToLong(&number))
		return number >= 1 && number <= kLastElement ? std::optional<int>(static_cast<int>(number))
													 : std::nullopt;
	for (int element = 1; element <= kLastElement; element++)
		if (AtomLabel(parent_->GetPrefs(), element - 1).Trim().IsSameAs(entry, false))
			return element;
	return std::nullopt;
}

std::optional<double> ZMatrixDialog::ParseValue(const wxString & text, int part) {
	double value = 0.0;
	if ((!text.ToDouble(&value) && !text.ToCDouble(&value)) || !std::isfinite(value)) {
		ShowMessage(wxString::Format(_("\"%s\" is not a number."), text));
		return std::nullopt;
	}
	if (part == 0 && (value < 0.1 || value > 1000.0)) {
		ShowMessage(_("A length must be from 0.1 to 1000 Angstrom."));
		return std::nullopt;
	}
	if (part == 1 && (value < 0.0 || value > 180.0)) {
		ShowMessage(_("An angle must be from 0 to 180 degrees."));
		return std::nullopt;
	}
	return part == 2 ? Wrapped(value) : value;
}

wxString ZMatrixDialog::CellText(long atom, int column) const {
	const MoleculeData & data = *parent_->GetData();
	if (atom < 0 || atom >= data.GetCurrentFramePtr()->GetNumAtoms()) return wxEmptyString;
	if (column == 0) return AtomName(atom);
	const int part = PartOf(column);
	const Internals * internals = data.GetInternalCoordinates();
	const MOPacInternals * zmatrix = internals ? internals->GetMOPacStyle() : nullptr;
	if (part >= mmp::ReferenceCount(atom) || !zmatrix || atom >= zmatrix->GetNumAtoms())
		return wxEmptyString;
	return IsReference(column) ? AtomName(zmatrix->GetConnection(atom, static_cast<short>(part)))
							   : ValueText(zmatrix->GetValue(atom, static_cast<short>(part)), part);
}

void ZMatrixDialog::Change(const std::function<void()> & change) {
	parent_->StopAnimations(); // puts the atoms back at rest
	turning_ = false;
	parent_->CreateFrameSnapShot();
	change();
	parent_->AtomsChanged(true, true);
}

void ZMatrixDialog::SetInternal(long atom, int part, double value) {
	MoleculeData * data = parent_->GetData();
	MOPacInternals & zmatrix = mmp::CurrentZMatrix(*data);
	zmatrix.SetValue(atom, static_cast<short>(part), static_cast<float>(value));
	zmatrix.InternalsToCartesians(data, parent_->GetPrefs(), atom);
}

void ZMatrixDialog::EditCell(long atom, int column, const wxString & text) {
	ShowMessage(wxEmptyString);
	MoleculeData * data = parent_->GetData();
	if (column == 0) {
		// "N" or "7"; the number shown after the symbol may still be there
		wxString symbol = text;
		symbol.Trim(true).Trim(false);
		const wxString number = wxString::Format(wxT("%ld"), atom + 1);
		std::optional<int> element = ParseElement(symbol);
		if (!element && symbol.EndsWith(number, &symbol)) element = ParseElement(symbol);
		if (!element) {
			ShowMessage(wxString::Format(_("\"%s\" is not an element."), text));
			return;
		}
		Change(
			[&] { data->GetCurrentFramePtr()->SetAtomType(atom, static_cast<short>(*element)); });
		return;
	}
	const int part = PartOf(column);
	if (IsReference(column)) {
		const std::optional<long> reference = ParseAtom(text);
		if (!reference || *reference >= atom) {
			ShowMessage(wxString::Format(_("%s can only refer to an atom above it, not to \"%s\"."),
										 AtomName(atom), text));
			return;
		}
		Change([&] { mmp::SetZMatrixReference(*data, atom, part, *reference); });
		return;
	}
	if (const std::optional<double> value = ParseValue(text, part))
		Change([&] { SetInternal(atom, part, *value); });
}

long ZMatrixDialog::SelectedAtom() const { return picked_.size() == 1 ? picked_[0] : -1; }

void ZMatrixDialog::SelectAtoms(const std::vector<long> & atoms) {
	Frame * frame = parent_->GetData()->GetCurrentFramePtr();
	frame->resetAllSelectState();
	for (long atom : atoms) frame->SetAtomSelection(atom, true);
	parent_->ReleaseLists();
	parent_->SelectionChanged(true); // which also calls SelectionChanged here
	parent_->ResetView();
}

void ZMatrixDialog::SelectionChanged() {
	const Frame & frame = *parent_->GetData()->GetCurrentFramePtr();
	const long atoms = frame.GetNumAtoms();
	const std::vector<long> before = picked_;
	picked_.erase(
		std::remove_if(picked_.begin(), picked_.end(),
					   [&](long atom) { return atom >= atoms || !frame.GetAtomSelection(atom); }),
		picked_.end());
	std::vector<bool> known(static_cast<std::size_t>(atoms), false);
	for (long atom : picked_) known[static_cast<std::size_t>(atom)] = true;
	for (long atom = 0; atom < atoms; atom++)
		if (!known[static_cast<std::size_t>(atom)] && frame.GetAtomSelection(atom))
			picked_.push_back(atom);

	selecting_ = true;
	const wxArrayInt rows = grid_->GetSelectedRows();
	bool same = rows.size() == picked_.size();
	for (int row : rows) same = same && row < atoms && frame.GetAtomSelection(row);
	if (!same) {
		grid_->ClearSelection();
		for (long atom : picked_) grid_->SelectRow(static_cast<int>(atom), true);
		if (!picked_.empty()) grid_->MakeCellVisible(static_cast<int>(picked_.back()), 0);
	}
	selecting_ = false;
	if (picked_ != before) {
		turning_ = false;
		ShowSelection();
	}
}

void ZMatrixDialog::OnGridSelection() {
	if (selecting_ || selectionPending_) return;
	// A click sends several events, some before the selection is complete, so it is read
	// once, after them.
	selectionPending_ = true;
	CallAfter(&ZMatrixDialog::ApplyRowSelection);
}

void ZMatrixDialog::ApplyRowSelection() {
	selectionPending_ = false;
	const Frame & frame = *parent_->GetData()->GetCurrentFramePtr();
	const wxArrayInt rows = grid_->GetSelectedRows();
	std::vector<long> atoms(rows.begin(), rows.end());
	if (atoms.empty() && grid_->GetGridCursorRow() >= 0) // moved with the keyboard
		atoms.push_back(grid_->GetGridCursorRow());
	bool same = static_cast<long>(atoms.size()) == frame.GetNumAtomsSelected();
	for (long atom : atoms) same = same && frame.GetAtomSelection(atom);
	if (same)
		SelectionChanged(); // selects the row again if only the grid lost it
	else
		SelectAtoms(atoms);
}

void ZMatrixDialog::ShowSelection() {
	std::vector<long> references;
	std::vector<SceneColor> colors;
	const long atom = SelectedAtom();
	if (atom > 0) {
		const MOPacInternals & zmatrix = mmp::CurrentZMatrix(*parent_->GetData());
		for (int part = 0; part < mmp::ReferenceCount(atom); part++) {
			references.push_back(zmatrix.GetConnection(atom, static_cast<short>(part)));
			colors.push_back(ToScene(PartColors()[static_cast<std::size_t>(part)]));
		}
	}
	parent_->ShowReferenceAtoms(references, colors);
	ShowTurn();
	SuggestNewAtom();
}

void ZMatrixDialog::ShowTurn() {
	const long atom = SelectedAtom();
	const bool possible = atom > 2;
	turnSlider_->Enable(possible);
	turnText_->Enable(possible);
	if (!possible) {
		turnLabel_->SetLabel(atom < 0 ? _("Select an atom to turn it")
									  : wxString::Format(_("%s has no dihedral"), AtomName(atom)));
		turnSlider_->SetValue(0);
		turnText_->ChangeValue(wxEmptyString);
		return;
	}
	const MOPacInternals & zmatrix = *parent_->GetData()->GetInternalCoordinates()->GetMOPacStyle();
	turnLabel_->SetLabel(wxString::Format(_("Turn %s about %s-%s"), AtomName(atom),
										  AtomName(zmatrix.GetConnection(atom, 0)),
										  AtomName(zmatrix.GetConnection(atom, 1))));
	const double value = zmatrix.GetValue(atom, 2);
	if (!turning_) turnSlider_->SetValue(static_cast<int>(std::lround(value)));
	turnText_->ChangeValue(ValueText(value, 2));
}

void ZMatrixDialog::SuggestNewAtom() {
	const Frame & frame = *parent_->GetData()->GetCurrentFramePtr();
	bool fragments = false;
	for (const mpAtom & atom : frame.GetAtoms())
		fragments = fragments || atom.IsEffectiveFragment();
	const std::optional<int> element = ParseElement(elementBox_->GetValue());
	addButton_->Enable(!fragments && element);
	addButton_->SetToolTip(
		fragments ? _("Not with effective fragments, which must be the last atoms") : wxString());
	const mmp::ZMatrixEntry entry = mmp::SuggestAtom(frame, element.value_or(6), picked_);
	const std::size_t count = static_cast<std::size_t>(mmp::ReferenceCount(frame.GetNumAtoms()));
	for (std::size_t part = 0; part < 3; part++) {
		const bool used = part < count;
		referenceTexts_[part]->Enable(used);
		valueTexts_[part]->Enable(used);
		referenceTexts_[part]->ChangeValue(used ? AtomName(entry.references[part]) : wxString());
		valueTexts_[part]->ChangeValue(used ? ValueText(entry.values[part], static_cast<int>(part))
											: wxString());
	}
}

void ZMatrixDialog::ShowSummary() {
	MoleculeData & data = *parent_->GetData();
	const Frame & frame = *data.GetCurrentFramePtr();
	const long atoms = frame.GetNumAtoms();
	const long coordinates = atoms > 2 ? 3 * atoms - 6 : std::max(atoms - 1, 0L);
	summary_->SetLabel(
		atoms == 0 ? _("No atoms yet: add the first one, or paste a z-matrix.")
				   : wxString::Format(wxPLURAL("%ld atom", "%ld atoms", atoms), atoms) + wxT(", ") +
						 wxString::Format(wxPLURAL("%ld internal coordinate",
												   "%ld internal coordinates", coordinates),
										  coordinates));
	chooseButton_->Enable(atoms > 1);
	copyButton_->Enable(atoms > 0);

	const std::vector<long> without = mmp::AtomsWithoutDihedral(mmp::CurrentZMatrix(data), frame);
	wxString text;
	if (!without.empty()) {
		for (std::size_t i = 0; i < without.size() && i < kNamedAtoms; i++)
			text += (i ? wxT(", ") : wxT("")) + AtomName(without[i]);
		if (without.size() > kNamedAtoms)
			text += wxString::Format(_(" and %zu more"), without.size() - kNamedAtoms);
		text = _("The three atoms these are placed from lie in a line, so their dihedral means "
				 "nothing: ") +
			   text;
	}
	ShowMessage(text);
}

void ZMatrixDialog::ShowMessage(const wxString & message) {
	message_->SetLabel(message);
	message_->Wrap(std::max(message_->GetSize().GetWidth(), kTextWidth));
}

void ZMatrixDialog::UpdateWindowTitle() {
	SetTitle(parent_->GetTitle() + wxT(" ") + _("Z-Matrix"));
}

void ZMatrixDialog::FrameChanged() {
	MoleculeData & data = *parent_->GetData();
	mmp::CurrentZMatrix(data);
	selecting_ = true;
	table_->SetRows(static_cast<int>(data.GetCurrentFramePtr()->GetNumAtoms()));
	selecting_ = false;
	grid_->ForceRefresh();
	SelectionChanged();
	ShowSelection();
	ShowSummary();
	GetMenuBar()->UpdateMenus(); // the shortcuts of Undo and Redo work only once they are enabled
}

void ZMatrixDialog::ShowWholeMolecule(float sizeBefore) {
	MoleculeData & data = *parent_->GetData();
	const float size = data.GetMaxSize();
	const long atoms = data.GetCurrentFramePtr()->GetNumAtoms();
	// The first atoms are on one side of the window, which is centered on atom 1
	const bool tooSmall = atoms <= 4 || 1.1f * (size + 1.0f) > data.GetMoleculeSize();
	if (atoms > 1 && size > sizeBefore && tooSmall) parent_->ResetModel(true);
}

void ZMatrixDialog::OnElement(wxCommandEvent & WXUNUSED(event)) { SuggestNewAtom(); }

void ZMatrixDialog::OnAdd(wxCommandEvent & WXUNUSED(event)) {
	MoleculeData & data = *parent_->GetData();
	const long atoms = data.GetCurrentFramePtr()->GetNumAtoms();
	const std::size_t count = static_cast<std::size_t>(mmp::ReferenceCount(atoms));
	const std::optional<int> element = ParseElement(elementBox_->GetValue());
	if (!element || !addButton_->IsEnabled()) return;
	mmp::ZMatrixEntry entry;
	for (std::size_t part = 0; part < count; part++) {
		const wxString text = referenceTexts_[part]->GetValue();
		const std::optional<long> reference = ParseAtom(text);
		if (!reference) {
			ShowMessage(wxString::Format(_("There is no atom \"%s\"."), text));
			return;
		}
		if (std::find(entry.references.begin(), entry.references.end(), *reference) !=
			entry.references.end()) {
			ShowMessage(_("The atoms a new one is placed from must be different."));
			return;
		}
		const std::optional<double> value =
			ParseValue(valueTexts_[part]->GetValue(), static_cast<int>(part));
		if (!value) return;
		entry.references[part] = *reference;
		entry.values[part] = *value;
	}
	const float sizeBefore = atoms ? data.GetMaxSize() : 0.0f;
	Change([&] { mmp::AddZMatrixAtom(data, *element, entry); });
	ShowWholeMolecule(sizeBefore);
	// Ready for the next atom
	const std::vector<long> next = {mmp::AtomToAddTo(*data.GetCurrentFramePtr())};
	if (picked_ != next) SelectAtoms(next);
}

void ZMatrixDialog::OnSlider(wxCommandEvent & WXUNUSED(event)) {
	const long atom = SelectedAtom();
	if (atom < 3) return;
	const int value = turnSlider_->GetValue();
	const MOPacInternals & zmatrix = mmp::CurrentZMatrix(*parent_->GetData());
	// Letting go of the slider may send its last value again
	if (std::lround(zmatrix.GetValue(atom, 2)) == value) return;
	if (!turning_) {
		Change([&] { SetInternal(atom, 2, value); });
		turning_ = true;
		return;
	}
	SetInternal(atom, 2, value);
	parent_->AtomsChanged(true, true);
}

void ZMatrixDialog::OnSliderDone(wxScrollEvent & event) {
	turning_ = false;
	event.Skip();
}

void ZMatrixDialog::OnTurnText(wxCommandEvent & WXUNUSED(event)) {
	const long atom = SelectedAtom();
	if (atom < 3) return;
	if (const std::optional<double> value = ParseValue(turnText_->GetValue(), 2))
		Change([&] { SetInternal(atom, 2, *value); });
}

void ZMatrixDialog::OnChooseReferences(wxCommandEvent & WXUNUSED(event)) {
	Change([this] { mmp::ChooseReferencesFromBonds(*parent_->GetData()); });
}

void ZMatrixDialog::OnPaste(wxCommandEvent & WXUNUSED(event)) {
	parent_->StopAnimations();
	MoleculeData & data = *parent_->GetData();
	PasteDialog dialog(this, *parent_->GetPrefs());
	dialog.SetTarget(data);
	if (dialog.ShowModal() != wxID_OK) return;
	const bool first = data.GetCurrentFramePtr()->GetNumAtoms() == 0;
	Change([&] { mmp::ApplyZMatrix(data, dialog.Read(), *parent_->GetPrefs()); });
	if (first) parent_->ResetModel(true);
}

void ZMatrixDialog::OnCopy(wxCommandEvent & WXUNUSED(event)) { parent_->CopyCoordinates(1); }

void ZMatrixDialog::OnClose(wxCommandEvent & WXUNUSED(event)) { parent_->CloseZMatrixWindow(); }

void ZMatrixDialog::OnCloseWindow(wxCloseEvent & WXUNUSED(event)) { parent_->CloseZMatrixWindow(); }
