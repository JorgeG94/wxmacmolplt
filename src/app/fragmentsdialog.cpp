#include "Globals.h"
#include "mmp_gl.h"

#include "wx/wxprec.h"

#include "wx/wx.h"

#include "Frame.h"
#include "CML.h"
#include "MolDisplayWin.h"
#include "MoleculeData.h"
#include "Scene.h"
#include "fragmentsdialog.h"

#include <wx/imaglist.h>

#include <algorithm>
#include <utility>

namespace {

const int kSwatchSize = 14;
/// Atom pairs named in the warning; the rest are only counted.
const std::size_t kNamedBonds = 8;
const int kTextWidth = 540;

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
		: wxListCtrl(parent, wxID_ANY, wxDefaultPosition, wxSize(kTextWidth, 320),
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

void FragmentsDialog::UpdateWindowTitle() {
	SetTitle(parent_->GetTitle() + wxT(" ") + _("Fragments"));
}

void FragmentsDialog::FrameChanged() {
	const MoleculeData & data = *parent_->GetData();
	const Frame & frame = *data.GetCurrentFramePtr();
	const std::size_t before = fragmentation_.fragments.size();
	fragmentation_ = data.GetFragmentation();
	hasCharges_ = !frame.GetFrameFragmentation().Empty();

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
			_("Warning: cut bonds not listed in the deck (mqc adds no hydrogen there): ") + names);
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
