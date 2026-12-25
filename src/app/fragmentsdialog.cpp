#include "Globals.h"
#include "mmp_gl.h"

#include "wx/wxprec.h"

#include "wx/wx.h"

#include "Frame.h"
#include "CML.h"
#include "FrameFragmenter.h"
#include "MolDisplayWin.h"
#include "MoleculeData.h"
#include "Scene.h"
#include "WxCoreConvert.h"
#include "fragmentsdialog.h"

#include <wx/imaglist.h>
#include <wx/spinctrl.h>

#include <algorithm>
#include <initializer_list>
#include <utility>

namespace {

const int kSwatchSize = 14;
/// Atom pairs named in the warning; the rest are only counted.
const std::size_t kNamedBonds = 8;
const int kTextWidth = 540;

const int kMostAtoms = 100000;

/// The entries of the choices, in their order.
enum Divide { kMolecules, kBySize, kByCount };
enum Close { kHydrogenCaps, kFrozenOrbitals };

enum Column { kNumber, kFormula, kAtoms, kCharge, kMultiplicity, kCutBonds };

wxBitmap Swatch(const SceneColor & color) {
	wxImage image(kSwatchSize, kSwatchSize);
	const auto byte = [](float value) { return static_cast<unsigned char>(value * 255.0f + 0.5f); };
	image.SetRGB(wxRect(0, 0, kSwatchSize, kSwatchSize), byte(color.r), byte(color.g),
				 byte(color.b));
	return wxBitmap(image);
}

} // namespace

class FragmentsDialog::List : public wxListCtrl {
public:
	List(wxWindow * parent, const FragmentsDialog & owner)
		: wxListCtrl(parent, wxID_ANY, wxDefaultPosition, wxSize(kTextWidth, 240),
					 wxLC_REPORT | wxLC_VIRTUAL),
		  owner_(owner) {}

private:
	wxString OnGetItemText(long item, long column) const override {
		return owner_.RowText(item, column);
	}
	int OnGetItemImage(long item) const override {
		return item < static_cast<long>(owner_.rows_.size())
				   ? owner_.rows_[static_cast<std::size_t>(item)].swatch
				   : -1;
	}

	const FragmentsDialog & owner_;
};

FragmentsDialog::FragmentsDialog(MolDisplayWin * parent)
	: wxFrame(parent, wxID_ANY, _("Fragments"), wxDefaultPosition, wxDefaultSize,
			  wxCAPTION | wxRESIZE_BORDER | wxSYSTEM_MENU | wxCLOSE_BOX),
	  parent_(parent) {
	CreateMenus();
	CreateControls();
	Bind(wxEVT_CLOSE_WINDOW, &FragmentsDialog::OnCloseWindow, this);
	UpdateWindowTitle();
	FrameChanged();
	Fit();
	Centre();
}

void FragmentsDialog::CreateMenus() {
	wxMenuBar * menuBar = new wxMenuBar;
	wxMenu * file = new wxMenu;
	file->Append(wxID_NEW, _("&New\tCtrl+N"));
	file->Append(wxID_OPEN, _("&Open ...\tCtrl+O"));
	file->Append(wxID_CLOSE, _("&Close Window\tCtrl+W"));
	file->AppendSeparator();
	file->Append(wxID_EXIT, _("&Quit\tCtrl+Q"));
	menuBar->Append(file, _("&File"));
	wxMenu * edit = new wxMenu;
	edit->Append(wxID_PREFERENCES, _("Global Pr&eferences"));
	menuBar->Append(edit, _("&Edit"));
	wxMenu * window = new wxMenu;
	window->Append(MMP_MOLECULEDISPLAYWINDOW, _("&Molecule Display"));
	window->Append(MMP_COORDSWINDOW, _("&Coordinates"));
	window->Append(MMP_BONDSWINDOW, _("&Bonds"));
	menuBar->Append(window, _("&Subwindow"));
	SetMenuBar(menuBar);

	Bind(wxEVT_MENU, &FragmentsDialog::OnClose, this, wxID_CLOSE);
}

void FragmentsDialog::CreateControls() {
	panel_ = new wxPanel(this);
	wxBoxSizer * outer = new wxBoxSizer(wxVERTICAL);
	panel_->SetSizer(outer);
	CreateFragmenterControls(outer);

	list_ = new List(panel_, *this);
	const std::pair<wxString, int> columns[] = {{_("Fragment"), 100}, {_("Formula"), 130},
												{_("Atoms"), 60},     {_("Charge"), 70},
												{_("Mult."), 60},     {_("Cut bonds"), 90}};
	for (const auto & [title, width] : columns)
		list_->AppendColumn(title, wxLIST_FORMAT_LEFT, width);
	outer->Add(list_, 1, wxEXPAND | wxALL, 5);
	totals_ = new wxStaticText(panel_, wxID_ANY, wxEmptyString);
	outer->Add(totals_, 0, wxLEFT | wxRIGHT | wxBOTTOM, 10);
	warning_ = new wxStaticText(panel_, wxID_ANY, wxEmptyString);
	outer->Add(warning_, 0, wxLEFT | wxRIGHT | wxBOTTOM, 10);

	wxBoxSizer * frameSizer = new wxBoxSizer(wxVERTICAL);
	frameSizer->Add(panel_, 1, wxEXPAND);
	SetSizer(frameSizer);

	list_->Bind(wxEVT_LIST_ITEM_SELECTED, &FragmentsDialog::OnSelectionChanged, this);
	list_->Bind(wxEVT_LIST_ITEM_DESELECTED, &FragmentsDialog::OnSelectionChanged, this);
	list_->Bind(wxEVT_LIST_ITEM_FOCUSED, &FragmentsDialog::OnSelectionChanged, this);
}

void FragmentsDialog::CreateFragmenterControls(wxSizer * sizer) {
	wxStaticBoxSizer * box = new wxStaticBoxSizer(wxVERTICAL, panel_, _("Make fragments"));
	sizer->Add(box, 0, wxEXPAND | wxLEFT | wxRIGHT | wxTOP, 6);
	wxWindow * parent = box->GetStaticBox();
	wxFlexGridSizer * grid = new wxFlexGridSizer(2, 4, 8);
	grid->AddGrowableCol(1);
	box->Add(grid, 0, wxEXPAND | wxALL, 4);

	const auto row = [&](const wxString & name, wxWindow * control) {
		grid->Add(new wxStaticText(parent, wxID_ANY, name), 0, wxALIGN_CENTER_VERTICAL);
		grid->Add(control, 0, wxEXPAND);
	};
	const auto choice = [parent](std::initializer_list<wxString> entries) {
		wxChoice * result = new wxChoice(parent, wxID_ANY);
		for (const wxString & entry : entries) result->Append(entry);
		result->SetSelection(0);
		return result;
	};
	const auto spin = [parent](int value) {
		return new wxSpinCtrl(parent, wxID_ANY, wxEmptyString, wxDefaultPosition, wxDefaultSize,
							  wxSP_ARROW_KEYS, 1, kMostAtoms, value);
	};
	const auto text = [parent](const wxString & hint, const wxString & tip) {
		wxTextCtrl * result = new wxTextCtrl(parent, wxID_ANY);
		result->SetHint(hint);
		result->SetToolTip(tip);
		return result;
	};

	divideChoice_ = choice({_("One per molecule"), _("Limit the size of a fragment"),
							_("Choose the number of fragments")});
	row(_("Divide"), divideChoice_);

	wxBoxSizer * size = new wxBoxSizer(wxHORIZONTAL);
	sizeSpin_ = spin(40);
	cutCheck_ = new wxCheckBox(parent, wxID_ANY, _("Cut larger molecules"));
	cutCheck_->SetValue(true);
	groupCheck_ = new wxCheckBox(parent, wxID_ANY, _("Group smaller ones"));
	groupCheck_->SetToolTip(_("Merge whole molecules that touch, up to this size"));
	size->Add(sizeSpin_, 0, wxRIGHT, 8);
	size->Add(cutCheck_, 0, wxALIGN_CENTER_VERTICAL | wxRIGHT, 8);
	size->Add(groupCheck_, 0, wxALIGN_CENTER_VERTICAL);
	grid->Add(new wxStaticText(parent, wxID_ANY, _("Most atoms")), 0, wxALIGN_CENTER_VERTICAL);
	grid->Add(size, 0, wxEXPAND);
	countSpin_ = spin(4);
	row(_("Number of fragments"), countSpin_);

	wxBoxSizer * cuts = new wxBoxSizer(wxHORIZONTAL);
	closeChoice_ = choice({_("Hydrogen caps (MBE)"), _("Frozen orbitals (FMO)")});
	polarCheck_ = new wxCheckBox(parent, wxID_ANY, _("Also cut C-N, C-O and C-S"));
	polarCheck_->SetToolTip(
		_("Single bonds from a four-coordinate carbon; with hydrogen caps only"));
	cuts->Add(closeChoice_, 0, wxRIGHT, 8);
	cuts->Add(polarCheck_, 0, wxALIGN_CENTER_VERTICAL);
	grid->Add(new wxStaticText(parent, wxID_ANY, _("Close cut bonds with")), 0,
			  wxALIGN_CENTER_VERTICAL);
	grid->Add(cuts, 0, wxEXPAND);

	totalChargeText_ = text(_("not stated"), _("Charge of the whole structure. Needed when the "
											   "charge of a fragment cannot be told from the "
											   "geometry, as with a transition metal"));
	// 0 is also what a file without a charge gives, so it states nothing.
	MoleculeData * data = parent_->GetData();
	const long charge = data->GetCurrentFramePtr()->GetNumElectrons() - data->GetNumElectrons();
	if (charge) totalChargeText_->ChangeValue(wxString::Format(wxT("%ld"), charge));
	row(_("Total charge"), totalChargeText_);
	const wxString pairs = _("atom:value, atom:value");
	chargesText_ = text(pairs, _("Charges to use instead of those found, each for the fragment "
								 "that holds the atom. 12:2 gives the fragment of atom 12 the "
								 "charge 2"));
	row(_("Known charges"), chargesText_);
	multiplicitiesText_ = text(pairs, _("Spin multiplicities, each for the fragment that holds "
										"the atom. 12:5 makes the fragment of atom 12 a quintet"));
	row(_("Known multiplicities"), multiplicitiesText_);

	wxBoxSizer * actions = new wxBoxSizer(wxHORIZONTAL);
	box->Add(actions, 0, wxEXPAND | wxALL, 4);
	openShellCheck_ = new wxCheckBox(parent, wxID_ANY, _("Allow odd electron counts (doublets)"));
	fragmentButton_ = new wxButton(parent, wxID_ANY, _("Fragment"));
	removeButton_ = new wxButton(parent, wxID_ANY, _("Remove Fragments"));
	actions->Add(openShellCheck_, 1, wxALIGN_CENTER_VERTICAL);
	actions->Add(removeButton_, 0, wxRIGHT, 8);
	actions->Add(fragmentButton_);

	notesText_ =
		new wxTextCtrl(parent, wxID_ANY, wxEmptyString, wxDefaultPosition, wxSize(kTextWidth, 60),
					   wxTE_MULTILINE | wxTE_READONLY | wxTE_WORDWRAP);
	box->Add(notesText_, 0, wxEXPAND | wxALL, 4);

	divideChoice_->Bind(wxEVT_CHOICE, &FragmentsDialog::OnDivide, this);
	closeChoice_->Bind(wxEVT_CHOICE, &FragmentsDialog::OnDivide, this);
	fragmentButton_->Bind(wxEVT_BUTTON, &FragmentsDialog::OnFragment, this);
	removeButton_->Bind(wxEVT_BUTTON, &FragmentsDialog::OnRemove, this);
}

void FragmentsDialog::ShowFragmenterState() {
	const Frame & frame = *parent_->GetData()->GetCurrentFramePtr();
	const int divide = divideChoice_->GetSelection();
	for (wxWindow * control : std::initializer_list<wxWindow *>{sizeSpin_, cutCheck_, groupCheck_})
		control->Enable(divide == kBySize);
	countSpin_->Enable(divide == kByCount);
	closeChoice_->Enable(divide != kMolecules);
	polarCheck_->Enable(divide != kMolecules && closeChoice_->GetSelection() == kHydrogenCaps);

	const bool possible = mmp::CanFragment(frame);
	fragmentButton_->Enable(possible);
	fragmentButton_->SetToolTip(
		possible ? _("Divide the current frame; its fragments are replaced")
				 : _("Needs atoms, and none that are effective fragments or SIMOMM atoms"));
	// The fragments of GAMESS FMO options belong to the Input Builder.
	removeButton_->Enable(!frame.GetFrameFragmentation().Empty());
}

std::optional<mmp::FragmenterOptions> FragmentsDialog::ReadOptions() {
	mmp::FragmenterOptions options;
	const int divide = divideChoice_->GetSelection();
	if (divide == kBySize) {
		if (cutCheck_->GetValue()) options.maxAtoms = sizeSpin_->GetValue();
		if (groupCheck_->GetValue()) options.groupAtoms = sizeSpin_->GetValue();
	} else if (divide == kByCount) {
		options.fragmentCount = countSpin_->GetValue();
	}
	if (divide != kMolecules) {
		options.frozenOrbitals = closeChoice_->GetSelection() == kFrozenOrbitals;
		options.allowPolarCuts = !options.frozenOrbitals && polarCheck_->GetValue();
	}
	options.allowOpenShell = openShellCheck_->GetValue();

	wxString charge = totalChargeText_->GetValue();
	charge.Trim(true).Trim(false);
	long total = 0;
	if (!charge.empty()) {
		if (!charge.ToLong(&total)) {
			notesText_->ChangeValue(_("The total charge is not a whole number."));
			return std::nullopt;
		}
		options.totalCharge = total;
	}
	const auto stated = [this](const wxTextCtrl * text, const wxString & name,
							   std::vector<mmp::StatedValue> & values) {
		const auto entered = mmp::ParseStatedValues(ToStd(text->GetValue()));
		if (entered)
			values = *entered;
		else
			notesText_->ChangeValue(
				wxString::Format(_("%s: write atom:value pairs, such as 12:2, 40:-1."), name));
		return entered.has_value();
	};
	if (!stated(chargesText_, _("Known charges"), options.fragmentCharges) ||
		!stated(multiplicitiesText_, _("Known multiplicities"), options.fragmentMultiplicities))
		return std::nullopt;
	return options;
}

void FragmentsDialog::OnDivide(wxCommandEvent & WXUNUSED(event)) { ShowFragmenterState(); }

void FragmentsDialog::OnFragment(wxCommandEvent & WXUNUSED(event)) {
	const std::optional<mmp::FragmenterOptions> options = ReadOptions();
	if (!options) return;
	parent_->StopAnimations(); // puts the atoms back at rest
	mmp::FragmenterResult result;
	try {
		const wxBusyCursor busy;
		result = mmp::FragmentFrame(*parent_->GetData()->GetCurrentFramePtr(), *options);
	} catch (const mmp::FragmenterError & error) {
		notesText_->ChangeValue(_("Nothing was changed. ") + wxString::FromUTF8(error.what()));
		return;
	}
	parent_->SetFragments(result.fragmentation);
	wxString notes;
	for (const std::string & note : mmp::FragmenterNotes(result))
		notes += (notes.empty() ? wxT("") : wxT("\n")) + wxString::FromUTF8(note.c_str());
	notesText_->ChangeValue(notes);
}

void FragmentsDialog::OnRemove(wxCommandEvent & WXUNUSED(event)) { parent_->SetFragments({}); }

void FragmentsDialog::UpdateWindowTitle() {
	SetTitle(parent_->GetTitle() + wxT(" ") + _("Fragments"));
}

void FragmentsDialog::FrameChanged() {
	const MoleculeData & data = *parent_->GetData();
	const Frame & frame = *data.GetCurrentFramePtr();
	const std::size_t before = fragmentation_.fragments.size();
	mmp::Fragmentation fragmentation = data.GetFragmentation();
	const std::pair<long, long> shown(data.GetCurrentFrame(), frame.GetNumAtoms());
	// Also called when neither changed; what was said of the result still holds then.
	if (!(fragmentation == fragmentation_) || shown != shownFrame_)
		notesText_->ChangeValue(wxEmptyString);
	shownFrame_ = shown;
	fragmentation_ = std::move(fragmentation);
	hasCharges_ = !frame.GetFrameFragmentation().Empty();
	ShowFragmenterState();

	const std::size_t count = fragmentation_.fragments.size();
	// Picks are row numbers: they mean nothing for a different set of rows.
	if (before && before != count && !parent_->PickedFragments().empty())
		parent_->ShowFragments(parent_->ColorsByFragment(), {});

	rows_.assign(count, Row());
	const mmp::FragmentMembership membership =
		mmp::MembershipOf(fragmentation_, static_cast<std::size_t>(frame.GetNumAtoms()));
	const std::vector<long> cuts = mmp::CutBondCounts(fragmentation_, membership, frame.GetBonds());
	const std::vector<SceneColor> colors = SceneBuilder::FragmentColors(data);

	wxImageList * swatches = new wxImageList(kSwatchSize, kSwatchSize, false);
	std::vector<SceneColor> used;
	for (std::size_t i = 0; i < count && i < colors.size(); i++) {
		const auto same = [&](const SceneColor & other) {
			return other.r == colors[i].r && other.g == colors[i].g && other.b == colors[i].b;
		};
		auto found = std::find_if(used.begin(), used.end(), same);
		if (found == used.end()) {
			swatches->Add(Swatch(colors[i]));
			found = used.insert(used.end(), colors[i]);
		}
		rows_[i].swatch = static_cast<int>(found - used.begin());
		rows_[i].cutBonds = cuts[i];
	}
	list_->AssignImageList(swatches, wxIMAGE_LIST_SMALL);

	selecting_ = true;
	list_->SetItemCount(static_cast<long>(count));
	selecting_ = false;
	SelectPicked();
	list_->Refresh();
	FillSummary();
}

void FragmentsDialog::FillSummary() {
	const Frame & frame = *parent_->GetData()->GetCurrentFramePtr();
	warning_->SetLabel(wxEmptyString);
	if (fragmentation_.Empty()) {
		totals_->SetLabel(_("This frame has no fragments."));
		return;
	}
	const mmp::FragmentMembership membership =
		mmp::MembershipOf(fragmentation_, static_cast<std::size_t>(frame.GetNumAtoms()));
	long shared = 0, uncovered = 0, cut = 0;
	for (const std::vector<long> & holders : membership) {
		if (holders.size() > 1) shared++;
		if (holders.empty()) uncovered++;
	}
	for (const Bond & bond : frame.GetBonds())
		if (mmp::IsCutBond(membership, bond.Atom1, bond.Atom2, bond.Order)) cut++;
	totals_->SetLabel(wxString::Format(
		_("%zu fragments, %ld atoms (%ld shared, %ld in none), %ld cut bonds"),
		fragmentation_.fragments.size(), frame.GetNumAtoms(), shared, uncovered, cut));

	const std::vector<mmp::AtomPair> unlisted =
		mmp::UnlistedCutBonds(fragmentation_, membership, frame.GetBonds());
	if (!unlisted.empty()) {
		wxString names;
		for (std::size_t i = 0; i < unlisted.size() && i < kNamedBonds; i++) {
			if (i) names += wxT(", ");
			names += AtomName(unlisted[i].first) + wxT("-") + AtomName(unlisted[i].second);
		}
		if (unlisted.size() > kNamedBonds)
			names += wxString::Format(_(" and %zu more"), unlisted.size() - kNamedBonds);
		warning_->SetLabel(
			_("Warning: these bonds between fragments get no hydrogen cap in metalquicha: ") +
			names);
		warning_->Wrap(kTextWidth - 10);
	}
	panel_->Layout();
}

wxString FragmentsDialog::RowText(long row, long column) const {
	if (row < 0 || row >= static_cast<long>(rows_.size())) return wxEmptyString;
	const mmp::Fragment & fragment = fragmentation_.fragments[static_cast<std::size_t>(row)];
	switch (column) {
		case kNumber:
			return wxString::Format(wxT("%ld"), row + 1);
		case kFormula: {
			const Frame & frame = *parent_->GetData()->GetCurrentFramePtr();
			std::vector<int> elements;
			for (long atom : fragment.atoms)
				if (atom < frame.GetNumAtoms())
					elements.push_back(static_cast<int>(frame.GetAtom(atom).GetType()));
			return wxString::FromUTF8(mmp::HillFormula(elements).c_str());
		}
		case kAtoms:
			return wxString::Format(wxT("%zu"), fragment.atoms.size());
		case kCharge:
			return hasCharges_ ? wxString::Format(wxT("%ld"), fragment.charge) : wxString(wxT("-"));
		case kMultiplicity:
			return hasCharges_ ? wxString::Format(wxT("%ld"), fragment.multiplicity)
							   : wxString(wxT("-"));
		case kCutBonds:
			return wxString::Format(wxT("%ld"), rows_[static_cast<std::size_t>(row)].cutBonds);
		default:
			return wxEmptyString;
	}
}

wxString FragmentsDialog::AtomName(long atom) const {
	const Frame & frame = *parent_->GetData()->GetCurrentFramePtr();
	wxString symbol =
		wxString::FromUTF8(CML_TypetoName(static_cast<int>(frame.GetAtom(atom).GetType())));
	return symbol + wxString::Format(wxT("%ld"), atom + 1);
}

void FragmentsDialog::SelectPicked() {
	selecting_ = true;
	std::vector<long> selected;
	for (long row = -1;
		 (row = list_->GetNextItem(row, wxLIST_NEXT_ALL, wxLIST_STATE_SELECTED)) >= 0;)
		selected.push_back(row);
	for (long row : selected) list_->SetItemState(row, 0, wxLIST_STATE_SELECTED);
	for (long row : parent_->PickedFragments())
		if (row >= 0 && row < list_->GetItemCount())
			list_->SetItemState(row, wxLIST_STATE_SELECTED, wxLIST_STATE_SELECTED);
	selecting_ = false;
}

void FragmentsDialog::OnSelectionChanged(wxListEvent & event) {
	event.Skip();
	if (selecting_ || selectionPending_) return;
	// Selecting a range sends an event per row, or none for some of them, so
	// the selection is read once, after the events.
	selectionPending_ = true;
	CallAfter(&FragmentsDialog::ApplySelection);
}

void FragmentsDialog::ApplySelection() {
	selectionPending_ = false;
	std::vector<long> picked;
	for (long row = -1;
		 (row = list_->GetNextItem(row, wxLIST_NEXT_ALL, wxLIST_STATE_SELECTED)) >= 0;)
		picked.push_back(row);
	if (picked == parent_->PickedFragments()) return;
	parent_->ShowFragments(parent_->ColorsByFragment() || !picked.empty(), picked);
}

void FragmentsDialog::OnClose(wxCommandEvent & WXUNUSED(event)) { parent_->CloseFragmentsWindow(); }

void FragmentsDialog::OnCloseWindow(wxCloseEvent & WXUNUSED(event)) {
	parent_->CloseFragmentsWindow();
}
