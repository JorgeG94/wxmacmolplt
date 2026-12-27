#include "Globals.h"
#include "mmp_gl.h"

#include "wx/wxprec.h"

#include "wx/wx.h"

#include "FileReader.h"
#include "Fragmentation.h"
#include "Frame.h"
#include "GeometryCleanup.h"
#include "MolDisplayWin.h"
#include "MoleculeData.h"
#include "Progress.h"
#include "WxCoreConvert.h"
#include "transitionstatedialog.h"

#include <wx/spinctrl.h>

#include <algorithm>
#include <array>
#include <cstddef>
#include <initializer_list>
#include <iterator>
#include <optional>

namespace {

const int kTextWidth = 560;
const int kMostPoints = 99;
/// Bonds named one by one; the rest are only counted.
const std::size_t kNamedBonds = 6;
/// More bonds changed than this suggests that the atoms are in another order.
const std::size_t kManyChanges = 6;

/// The entries of the bond choice: no bond, then these.
const std::array<BondOrder, 4> kBondOrders = {BondOrder::kSingleBond, BondOrder::kDoubleBond,
											  BondOrder::kTripleBond, BondOrder::kAromaticBond};

/// Whether every atom is in the same place in both, which have the same atoms.
bool Coincide(const Frame & a, const Frame & b) {
	return std::equal(a.GetAtoms().begin(), a.GetAtoms().end(), b.GetAtoms().begin(),
					  b.GetAtoms().end(), [](const mpAtom & one, const mpAtom & other) {
						  return (one.Position - other.Position).Magnitude() < 1.0e-3f;
					  });
}

wxString NamedList(const std::vector<wxString> & names) {
	wxString text;
	for (std::size_t i = 0; i < names.size() && i < kNamedBonds; i++)
		text += (i ? wxT(", ") : wxT("")) + names[i];
	if (names.size() > kNamedBonds)
		text += wxString::Format(_(" and %zu more"), names.size() - kNamedBonds);
	return text;
}

} // namespace

TransitionStateDialog::TransitionStateDialog(MolDisplayWin * parent)
	: wxFrame(parent, wxID_ANY, _("Transition State Setup"), wxDefaultPosition, wxDefaultSize,
			  wxCAPTION | wxRESIZE_BORDER | wxSYSTEM_MENU | wxCLOSE_BOX),
	  parent_(parent) {
	CreateMenus();
	CreateControls();
	Bind(wxEVT_CLOSE_WINDOW, &TransitionStateDialog::OnCloseWindow, this);
	UpdateWindowTitle();
	parent_->StopAnimations();

	// A document with several structures of one molecule may already hold both ends, such as
	// one saved from this workflow
	const MoleculeData & data = *parent_->GetData();
	reactant_ = data.GetFrame(0);
	const Frame * const last = data.GetFrame(data.GetNumFrames() - 1);
	if (last != reactant_ && mmp::CanStartPath(*reactant_) && mmp::SameAtoms(*reactant_, *last))
		product_ = last;
	FrameChanged();
	Fit();
	SetMinSize(GetSize());
	Centre();
}

void TransitionStateDialog::CreateMenus() {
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
	edit->Append(wxID_PASTE, _("&Paste into Molecule\tCtrl+V"));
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

	Bind(wxEVT_MENU, &TransitionStateDialog::OnClose, this, wxID_CLOSE);
}

void TransitionStateDialog::CreateControls() {
	panel_ = new wxPanel(this);
	wxBoxSizer * outer = new wxBoxSizer(wxVERTICAL);
	panel_->SetSizer(outer);
	CreateReactantControls(outer);
	CreateProductControls(outer);
	CreatePathControls(outer);
	CreateGuessControls(outer);
	// Three lines high, so that a message does not change the window
	message_ = new wxStaticText(panel_, wxID_ANY, wxEmptyString, wxDefaultPosition,
								wxSize(kTextWidth, 3 * (GetCharHeight() + 5)), wxST_NO_AUTORESIZE);
	outer->Add(message_, 0, wxEXPAND | wxALL, 10);

	wxBoxSizer * frameSizer = new wxBoxSizer(wxVERTICAL);
	frameSizer->Add(panel_, 1, wxEXPAND);
	SetSizer(frameSizer);
}

namespace {

/// The box of one step: rows of controls below each other.
class Step {
public:
	Step(wxWindow * panel, wxSizer * sizer, const wxString & title)
		: box_(new wxStaticBoxSizer(wxVERTICAL, panel, title)) {
		sizer->Add(box_, 0, wxEXPAND | wxLEFT | wxRIGHT | wxTOP, 6);
	}
	wxWindow * Parent() const { return box_->GetStaticBox(); }

	wxStaticText * Text(int lines) {
		wxStaticText * text = new wxStaticText(
			Parent(), wxID_ANY, wxEmptyString, wxDefaultPosition,
			wxSize(kTextWidth, lines * (Parent()->GetCharHeight() + 5)), wxST_NO_AUTORESIZE);
		box_->Add(text, 0, wxEXPAND | wxALL, 4);
		return text;
	}
	void Row(std::initializer_list<wxWindow *> controls) {
		wxBoxSizer * row = new wxBoxSizer(wxHORIZONTAL);
		for (wxWindow * control : controls)
			row->Add(control, 0, wxALIGN_CENTER_VERTICAL | wxRIGHT, 8);
		box_->Add(row, 0, wxEXPAND | wxALL, 4);
	}
	void Wide(wxWindow * control) { box_->Add(control, 0, wxEXPAND | wxLEFT | wxRIGHT, 4); }

	wxButton * Button(const wxString & label, const wxString & tip) const {
		wxButton * button = new wxButton(Parent(), wxID_ANY, label);
		button->SetToolTip(tip);
		return button;
	}
	wxStaticText * Label(const wxString & label) const {
		return new wxStaticText(Parent(), wxID_ANY, label);
	}

private:
	wxStaticBoxSizer * box_; ///< owned by the sizer it is in
};

} // namespace

void TransitionStateDialog::CreateReactantControls(wxSizer * sizer) {
	Step step(panel_, sizer, _("1. Reactant"));
	reactantText_ = step.Text(1);
	showReactant_ = step.Button(_("Show"), _("Show the reactant in the molecule window"));
	wxButton * draw = step.Button(_("Draw"), _("Show the reactant with the tools to draw it"));
	cleanReactant_ = step.Button(_("Clean Up"), _("Relax the reactant with a quick force field"));
	useAsReactant_ = step.Button(_("Use Frame Shown"),
								 _("Take the frame the molecule window shows as the reactant"));
	step.Row({draw, cleanReactant_, showReactant_, useAsReactant_});
	draw->Bind(wxEVT_BUTTON, &TransitionStateDialog::OnDraw, this);
	showReactant_->Bind(wxEVT_BUTTON, [this](wxCommandEvent &) { ShowFrame(reactant_); });
	cleanReactant_->Bind(wxEVT_BUTTON, [this](wxCommandEvent &) { CleanUp(reactant_); });
	useAsReactant_->Bind(wxEVT_BUTTON, &TransitionStateDialog::OnUseAsReactant, this);
}

void TransitionStateDialog::CreateProductControls(wxSizer * sizer) {
	Step step(panel_, sizer, _("2. Product"));
	productText_ = step.Text(1);
	copyReactant_ = step.Button(_("Start from Reactant"),
								_("Copy the reactant, to change its bonds and clean it up. Its "
								  "atoms stay in the same order"));
	drawProduct_ = step.Button(_("Draw New"), _("Draw or paste the product in an empty frame"));
	openProduct_ =
		step.Button(_("Open File..."), _("Read the product, the last structure of a file"));
	useAsProduct_ = step.Button(_("Use Frame Shown"),
								_("Take the frame the molecule window shows as the product"));
	step.Row({copyReactant_, drawProduct_, openProduct_, useAsProduct_});

	// As wide as its longest text, so that the choice stays in place
	const wxString hint = _("To change a bond, select its two atoms");
	bondLabel_ =
		new wxStaticText(step.Parent(), wxID_ANY, hint, wxDefaultPosition,
						 wxSize(GetTextExtent(hint).GetWidth() + 10, -1), wxST_NO_AUTORESIZE);
	bondChoice_ = new wxChoice(step.Parent(), wxID_ANY);
	for (const wxString & entry :
		 {_("No bond"), _("Single"), _("Double"), _("Triple"), _("Aromatic")})
		bondChoice_->Append(entry);
	bondChoice_->SetToolTip(_("Make, break or change the bond between the two selected atoms"));
	step.Row({bondLabel_, bondChoice_});

	cleanProduct_ = step.Button(_("Clean Up"), _("Relax the product with a quick force field"));
	showProduct_ = step.Button(_("Show"), _("Show the product in the molecule window"));
	matchProduct_ =
		step.Button(_("Match Atoms"), _("Put the product's atoms in the order that changes the "
										"fewest bonds. Not for a reaction that turns a molecule "
										"into itself, whose bonds would then all stay"));
	step.Row({cleanProduct_, showProduct_, matchProduct_});
	changesText_ = step.Text(2);

	copyReactant_->Bind(wxEVT_BUTTON, &TransitionStateDialog::OnCopyReactant, this);
	drawProduct_->Bind(wxEVT_BUTTON, &TransitionStateDialog::OnDrawProduct, this);
	openProduct_->Bind(wxEVT_BUTTON, &TransitionStateDialog::OnOpenProduct, this);
	useAsProduct_->Bind(wxEVT_BUTTON, &TransitionStateDialog::OnUseAsProduct, this);
	bondChoice_->Bind(wxEVT_CHOICE, &TransitionStateDialog::OnBond, this);
	cleanProduct_->Bind(wxEVT_BUTTON, [this](wxCommandEvent &) { CleanUp(product_); });
	showProduct_->Bind(wxEVT_BUTTON, [this](wxCommandEvent &) { ShowFrame(product_); });
	matchProduct_->Bind(wxEVT_BUTTON, [this](wxCommandEvent &) { MatchProduct(); });
}

void TransitionStateDialog::CreatePathControls(wxSizer * sizer) {
	Step step(panel_, sizer, _("3. Path"));
	pointsSpin_ = new wxSpinCtrl(step.Parent(), wxID_ANY, wxEmptyString, wxDefaultPosition,
								 wxDefaultSize, wxSP_ARROW_KEYS, 1, kMostPoints, 9);
	pointsSpin_->SetToolTip(_("How many structures to make between the reactant and the product"));
	kindChoice_ = new wxChoice(step.Parent(), wxID_ANY);
	kindChoice_->Append(_("Even distances")); // in the order of mmp::PathKind
	kindChoice_->Append(_("Straight line"));
	kindChoice_->SetSelection(0);
	kindChoice_->SetToolTip(
		_("Even distances: every distance between two atoms changes evenly, so that atoms do not "
		  "run into each other (IDPP). Straight line: every atom goes straight to its place, the "
		  "linear least motion path"));
	makePath_ = step.Button(_("Make Path"), _("Turn the product onto the reactant and add the "
											  "structures between them as frames"));
	step.Row(
		{step.Label(_("Structures")), pointsSpin_, step.Label(_("by")), kindChoice_, makePath_});
	pathText_ = step.Text(1);
	makePath_->Bind(wxEVT_BUTTON, &TransitionStateDialog::OnMakePath, this);
}

void TransitionStateDialog::CreateGuessControls(wxSizer * sizer) {
	Step step(panel_, sizer, _("4. Transition state guess"));
	slider_ = new wxSlider(step.Parent(), wxID_ANY, 0, 0, 1);
	slider_->SetToolTip(_("Go along the path, from the reactant to the product"));
	step.Wide(slider_);
	guessText_ = step.Text(2);
	saddleSearch_ =
		step.Button(_("Set Up Saddle Search..."),
					_("Open the Input Builder on the structure shown, set to search for a "
					  "transition state"));
	step.Row({saddleSearch_});
	slider_->Bind(wxEVT_SLIDER, &TransitionStateDialog::OnSlider, this);
	saddleSearch_->Bind(wxEVT_BUTTON, &TransitionStateDialog::OnSaddleSearch, this);
}

long TransitionStateDialog::Find(const Frame * frame) const {
	const MoleculeData & data = *parent_->GetData();
	for (long i = 0; frame && i < data.GetNumFrames(); i++)
		if (data.GetFrame(i) == frame) return i;
	return -1;
}

long TransitionStateDialog::FramesBetween() const {
	const long first = Find(reactant_), last = Find(product_);
	return first >= 0 && last > first ? last - first - 1 : 0;
}

bool TransitionStateDialog::PathIsStale() const {
	if (path_.empty() || !reactant_ || !product_) return false;
	const auto differs = [](const Structure & made, const Frame & now) {
		const std::vector<mpAtom> & atoms = now.GetAtoms();
		if (atoms.size() != made.types.size()) return true;
		for (std::size_t i = 0; i < atoms.size(); i++)
			if (atoms[i].GetType() != made.types[i] ||
				(atoms[i].Position - made.places[i]).Magnitude() > 1.0e-4f)
				return true;
		return false;
	};
	return differs(pathStart_, *reactant_) || differs(pathEnd_, *product_);
}

bool TransitionStateDialog::CanCleanUp(const Frame * frame) const {
	return frame && !parent_->InSymmetryEditMode() && mmp::CanCleanUpGeometry(*frame);
}

wxString TransitionStateDialog::AtomName(const Frame & frame, long atom) const {
	return AtomLabel(parent_->GetPrefs(), frame.GetAtomType(atom) - 1).Trim() +
		   wxString::Format(wxT("%ld"), atom + 1);
}

wxString TransitionStateDialog::Describe(const Frame * frame) const {
	if (!frame) return wxEmptyString;
	const long atoms = frame->GetNumAtoms();
	wxString text = wxString::Format(_("Frame %ld: "), Find(frame) + 1);
	if (atoms == 0) return text + _("no atoms yet");
	std::vector<int> elements;
	for (const mpAtom & atom : frame->GetAtoms()) elements.push_back(atom.GetType());
	text += wxString::FromUTF8(mmp::HillFormula(elements).c_str()) + wxT(", ") +
			wxString::Format(wxPLURAL("%ld atom", "%ld atoms", atoms), atoms);
	if (frame == parent_->GetData()->GetCurrentFramePtr()) text += _(" (shown)");
	return text;
}

wxString TransitionStateDialog::PathProblem() const {
	if (!reactant_ || reactant_->GetNumAtoms() == 0) return _("First draw or open the reactant.");
	if (!product_ || product_->GetNumAtoms() == 0) return _("Next, the product.");
	if (!mmp::CanStartPath(*reactant_) || !mmp::CanStartPath(*product_))
		return _("There is no path for effective fragments or SIMOMM atoms.");
	std::vector<short> atoms[2];
	for (const mpAtom & atom : reactant_->GetAtoms()) atoms[0].push_back(atom.GetType());
	for (const mpAtom & atom : product_->GetAtoms()) atoms[1].push_back(atom.GetType());
	for (std::vector<short> & list : atoms) std::sort(list.begin(), list.end());
	if (atoms[0] != atoms[1])
		return _("The product must have the same atoms as the reactant, by-products included.");
	if (Find(product_) < Find(reactant_))
		return _("The product must be a later frame than the reactant.");
	return wxEmptyString;
}

wxString TransitionStateDialog::ChangesText() const {
	if (!PathProblem().empty()) return wxEmptyString;
	if (!mmp::SameAtoms(*reactant_, *product_))
		return _("The atoms are in another order than the reactant's. Match Atoms, or Make Path, "
				 "puts them in the same one.");
	const std::vector<mmp::BondChange> changes = mmp::BondChanges(*reactant_, *product_);
	if (changes.empty())
		return _("No bond breaks or forms. Select two atoms of the product to change their bond.");
	std::vector<wxString> broken, formed;
	for (const mmp::BondChange & change : changes)
		(change.forms ? formed : broken)
			.push_back(AtomName(*reactant_, change.atom1) + wxT("-") +
					   AtomName(*reactant_, change.atom2));
	wxString text;
	if (!broken.empty()) text += _("Breaks ") + NamedList(broken) + wxT(". ");
	if (!formed.empty()) text += _("Forms ") + NamedList(formed) + wxT(". ");
	if (changes.size() > kManyChanges)
		text += _("If these are too many, the atoms may be in another order: Match Atoms.");
	return text;
}

wxString TransitionStateDialog::GuessText() const {
	if (FramesBetween() == 0) return _("Make the path first.");
	const Frame & frame = *parent_->GetData()->GetCurrentFramePtr();
	const long at = Find(&frame) - Find(reactant_), last = FramesBetween() + 1;
	if (at < 0 || at > last) return _("The molecule window shows a frame outside the path.");
	wxString text = at == 0      ? _("The reactant")
					: at == last ? _("The product")
								 : wxString::Format(_("Structure %ld of %ld"), at, last - 1);
	if (!mmp::SameAtoms(*reactant_, *product_) || !mmp::SameAtoms(*reactant_, frame)) return text;
	std::vector<wxString> bonds;
	for (const mmp::BondChange & change : mmp::BondChanges(*reactant_, *product_)) {
		const float length =
			(frame.GetAtom(change.atom1).Position - frame.GetAtom(change.atom2).Position)
				.Magnitude();
		bonds.push_back(AtomName(frame, change.atom1) + wxT("-") + AtomName(frame, change.atom2) +
						wxString::Format(wxT(" %.2f "), length) + wxString::FromUTF8("\xC3\x85") +
						(change.forms ? _(" (forms)") : _(" (breaks)")));
	}
	return bonds.empty() ? text : text + wxT(": ") + NamedList(bonds);
}

void TransitionStateDialog::ShowState() {
	const Frame * const shown = parent_->GetData()->GetCurrentFramePtr();
	const bool hasReactant = reactant_ && reactant_->GetNumAtoms() > 0;
	const wxString problem = PathProblem();
	const long between = FramesBetween();
	const auto wrapped = [](wxStaticText * text, const wxString & label) {
		text->SetLabel(label);
		text->Wrap(std::max(text->GetSize().GetWidth(), kTextWidth));
	};

	reactantText_->SetLabel(reactant_
								? Describe(reactant_)
								: wxString(_("None: show its frame and press Use Frame Shown")));
	showReactant_->Enable(reactant_ && reactant_ != shown);
	cleanReactant_->Enable(CanCleanUp(reactant_));
	useAsReactant_->Enable(reactant_ != shown);

	productText_->SetLabel(product_ ? Describe(product_) : wxString(_("None yet")));
	for (wxButton * button : {copyReactant_, drawProduct_, openProduct_})
		button->Enable(hasReactant);
	useAsProduct_->Enable(product_ != shown && reactant_ != shown);
	showProduct_->Enable(product_ && product_ != shown);
	cleanProduct_->Enable(CanCleanUp(product_));
	matchProduct_->Enable(problem.empty() && mmp::CanCleanUpGeometry(*product_));
	wrapped(changesText_, ChangesText());

	makePath_->Enable(problem.empty());
	pathText_->SetLabel(
		!problem.empty() ? problem
		: PathIsStale()  ? _("The reactant or the product has changed: make the path again.")
		: !path_.empty() ? _("Made. Making it again replaces it.")
		: between > 0    ? wxString::Format(_("%ld frames are between the two already."), between)
						 : _("Ready."));

	slider_->Enable(between > 0);
	if (between > 0) {
		slider_->SetRange(0, static_cast<int>(between) + 1);
		const long at = Find(shown) - Find(reactant_);
		if (at >= 0 && at <= between + 1) slider_->SetValue(static_cast<int>(at));
	} else {
		slider_->SetRange(0, 1);
		slider_->SetValue(0);
	}
	wrapped(guessText_, GuessText());
	const long at = Find(shown);
	saddleSearch_->Enable(between > 0 && at > Find(reactant_) && at < Find(product_));
	ShowBondChoice();
}

void TransitionStateDialog::ShowBondChoice() {
	const Frame & frame = *parent_->GetData()->GetCurrentFramePtr();
	std::vector<long> picked;
	if (&frame == product_ || &frame == reactant_)
		for (long i = 0; i < frame.GetNumAtoms(); i++)
			if (frame.GetAtomSelection(i)) picked.push_back(i);
	const bool possible = picked.size() == 2;
	bondChoice_->Enable(possible);
	bondLabel_->SetLabel(possible ? wxString::Format(_("Bond between %s and %s"),
													 AtomName(frame, picked[0]),
													 AtomName(frame, picked[1]))
								  : wxString(_("To change a bond, select its two atoms")));
	int entry = possible ? 0 : wxNOT_FOUND;
	if (possible) {
		const long bond = frame.BondExists(picked[0], picked[1]);
		if (bond >= 0) {
			const auto order =
				std::find(kBondOrders.begin(), kBondOrders.end(), frame.GetBond(bond).Order);
			// A hydrogen bond is none of the entries
			entry = order == kBondOrders.end()
						? wxNOT_FOUND
						: static_cast<int>(std::distance(kBondOrders.begin(), order)) + 1;
		}
	}
	bondChoice_->SetSelection(entry);
	panel_->Layout();
}

void TransitionStateDialog::ShowMessage(const wxString & message) {
	message_->SetLabel(message);
	message_->Wrap(std::max(message_->GetSize().GetWidth(), kTextWidth));
}

void TransitionStateDialog::UpdateWindowTitle() {
	SetTitle(parent_->GetTitle() + wxT(" ") + _("Transition State Setup"));
}

void TransitionStateDialog::FrameChanged() {
	path_.erase(std::remove_if(path_.begin(), path_.end(),
							   [this](const Frame * frame) { return Find(frame) < 0; }),
				path_.end());
	if (Find(product_) < 0) {
		product_ = nullptr;
		productMade_ = false;
	}
	if (Find(reactant_) < 0) {
		// Pasting into an empty frame replaces it: what is shown now is the reactant
		const Frame * const shown = parent_->GetData()->GetCurrentFramePtr();
		const bool free =
			shown != product_ && std::find(path_.begin(), path_.end(), shown) == path_.end();
		reactant_ = free ? shown : nullptr;
	}
	ShowState();
	GetMenuBar()->UpdateMenus(); // the shortcuts of Undo and Redo work only once they are enabled
}

void TransitionStateDialog::SelectionChanged() { ShowBondChoice(); }

void TransitionStateDialog::ShowFrame(const Frame * frame) {
	const long index = Find(frame);
	if (index < 0) return;
	parent_->StopAnimations();
	if (frame == parent_->GetData()->GetCurrentFramePtr()) return;
	// Atoms that are not selected are dimmed, but not where none is
	parent_->SetHighliteMode(frame->GetNumAtomsSelected() > 0);
	parent_->ChangeFrames(index + 1);
}

void TransitionStateDialog::SetProduct(const Frame & source, bool copied) {
	MoleculeData & data = *parent_->GetData();
	std::vector<mpAtom> atoms = source.GetAtoms();
	for (mpAtom & atom : atoms) atom.SetSelectState(false);
	const std::vector<Bond> bonds = source.GetBonds();
	const std::vector<CPoint3D> offsets = source.GetSpecialAtomOffsets();
	const mmp::Fragmentation fragments =
		copied ? source.GetFrameFragmentation() : mmp::Fragmentation();

	parent_->StopAnimations();
	Frame * frame = nullptr;
	if (product_ && productMade_) {
		data.SetCurrentFrame(Find(product_) + 1);
		frame = data.GetCurrentFramePtr();
		frame->resetAllSelectState();
		parent_->CreateFrameSnapShot(); // the old product can be had back
	} else {
		data.SetCurrentFrame(Find(reactant_) + 1);
		frame = data.AddFrame(std::max<long>(static_cast<long>(atoms.size()), 1),
							  static_cast<long>(bonds.size()));
	}
	frame->RestoreAtomsAndBonds(atoms, bonds, offsets, fragments);
	product_ = frame;
	productMade_ = true;
	if (!atoms.empty()) data.AtomAdded(); // room for them
	parent_->SetHighliteMode(false);
	parent_->ResetAllWindows();
	parent_->Dirtify();
}

void TransitionStateDialog::MatchProduct() {
	if (!PathProblem().empty()) return;
	const wxBusyCursor busy;
	const std::optional<std::vector<long>> order = mmp::MatchAtoms(*reactant_, *product_);
	bool same = order.has_value();
	for (std::size_t i = 0; same && i < order->size(); i++)
		same = (*order)[i] == static_cast<long>(i);
	if (!order || same) {
		ShowMessage(_("The atoms are matched already: no other order found changes fewer bonds."));
		return;
	}
	ShowFrame(product_);
	parent_->CreateFrameSnapShot();
	mmp::ReorderAtoms(*parent_->GetData()->GetCurrentFramePtr(), *order);
	parent_->AtomsChanged(true, true);
	ShowMessage(_("The product's atoms now have the numbers of the reactant's. Check the bonds "
				  "that break and form above."));
}

void TransitionStateDialog::CleanUp(const Frame * frame) {
	if (!CanCleanUp(frame)) return;
	ShowMessage(wxEmptyString);
	ShowFrame(frame);
	wxCommandEvent unused;
	parent_->menuBuilderCleanUpGeometry(unused);
}

void TransitionStateDialog::OnUseAsReactant(wxCommandEvent & WXUNUSED(event)) {
	reactant_ = parent_->GetData()->GetCurrentFramePtr();
	if (product_ == reactant_) product_ = nullptr;
	path_.erase(std::remove(path_.begin(), path_.end(), reactant_), path_.end());
	ShowMessage(wxEmptyString);
	ShowState();
}

void TransitionStateDialog::OnDraw(wxCommandEvent & WXUNUSED(event)) {
	ShowFrame(reactant_);
	parent_->StartDrawing();
	ShowMessage(_("Draw in the molecule window, or paste coordinates there. Add hydrogens from "
				  "the Builder menu, then clean up."));
}

void TransitionStateDialog::OnCopyReactant(wxCommandEvent & WXUNUSED(event)) {
	if (!reactant_) return;
	SetProduct(*reactant_, true);
	parent_->StartSelecting();
	ShowMessage(_("Select two atoms in the molecule window, with Shift for the second, and set "
				  "their bond above, for each bond that changes. Then clean up."));
}

void TransitionStateDialog::OnDrawProduct(wxCommandEvent & WXUNUSED(event)) {
	if (!reactant_) return;
	SetProduct(Frame(nullptr), false);
	parent_->StartDrawing();
	ShowMessage(_("Draw the product in the molecule window, or paste its coordinates there. Its "
				  "atoms are matched to the reactant's when the path is made."));
}

void TransitionStateDialog::OnOpenProduct(wxCommandEvent & WXUNUSED(event)) {
	wxFileDialog dialog(this, _("Choose a file with the product"), wxEmptyString, wxEmptyString,
						wxFileSelectorDefaultWildcardStr, wxFD_OPEN | wxFD_FILE_MUST_EXIST);
	if (dialog.ShowModal() != wxID_OK || !reactant_) return;
	MoleculeData file(nullptr);
	Progress progress;
	WinPrefs prefs(*parent_->GetPrefs()); // a CML file may bring its own
	FileReader reader(&file, &prefs, &progress);
	{
		const wxBusyCursor busy;
		if (reader.ReadFile(ToStd(dialog.GetPath())) <= 0) {
			const char * const reason = reader.AbortMessage();
			ShowMessage(reason ? wxString::FromUTF8(reason)
							   : wxString(_("The file could not be read.")));
			return;
		}
	}
	const Frame & last = *file.GetFrame(file.GetNumFrames() - 1);
	if (last.GetNumAtoms() == 0) {
		ShowMessage(_("The file has no atoms."));
		return;
	}
	SetProduct(last, false);
	ShowMessage(wxEmptyString);
	if (PathProblem().empty() && !mmp::SameAtoms(*reactant_, *product_)) MatchProduct();
}

void TransitionStateDialog::OnUseAsProduct(wxCommandEvent & WXUNUSED(event)) {
	product_ = parent_->GetData()->GetCurrentFramePtr();
	productMade_ = false;
	path_.erase(std::remove(path_.begin(), path_.end(), product_), path_.end());
	ShowMessage(wxEmptyString);
	ShowState();
}

void TransitionStateDialog::OnBond(wxCommandEvent & WXUNUSED(event)) {
	const int entry = bondChoice_->GetSelection();
	Frame & frame = *parent_->GetData()->GetCurrentFramePtr();
	std::vector<long> picked;
	for (long i = 0; i < frame.GetNumAtoms(); i++)
		if (frame.GetAtomSelection(i)) picked.push_back(i);
	if (entry < 0 || picked.size() != 2) return;
	parent_->StopAnimations();
	parent_->CreateFrameSnapShot();
	long bond = frame.BondExists(picked[0], picked[1]);
	if (entry == 0) {
		frame.DeleteBond(bond);
	} else {
		if (bond < 0 && frame.AddBond(picked[0], picked[1])) bond = frame.GetNumBonds() - 1;
		frame.SetBondOrder(bond, kBondOrders[static_cast<std::size_t>(entry) - 1]);
	}
	parent_->AtomsChanged(true, true);
	ShowMessage(wxEmptyString);
}

void TransitionStateDialog::OnMakePath(wxCommandEvent & WXUNUSED(event)) {
	if (!PathProblem().empty()) return;
	parent_->StopAnimations();
	MoleculeData & data = *parent_->GetData();

	if (!mmp::SameAtoms(*reactant_, *product_)) {
		if (!mmp::CanCleanUpGeometry(*product_)) {
			ShowMessage(_("The product has computed results, so its atoms cannot be put in the "
						  "order of the reactant's. Use a frame without them."));
			return;
		}
		MatchProduct();
	}
	if (mmp::SameAtoms(*reactant_, *product_) && Coincide(*reactant_, *product_)) {
		ShowMessage(_("The reactant and the product are the same structure."));
		return;
	}

	// The frames to replace: those made here and, if the user agrees, others between the two
	std::vector<const Frame *> old = path_;
	long others = 0;
	for (long i = Find(reactant_) + 1; i < Find(product_); i++)
		if (std::find(path_.begin(), path_.end(), data.GetFrame(i)) == path_.end()) {
			old.push_back(data.GetFrame(i));
			others++;
		}
	if (others > 0 &&
		wxMessageBox(wxString::Format(
						 wxPLURAL("%ld frame between the reactant and the product was not made "
								  "here. Replace it by the path? This cannot be undone.",
								  "%ld frames between the reactant and the product were not made "
								  "here. Replace them by the path? This cannot be undone.",
								  others),
						 others),
					 _("Make Path"), wxYES_NO | wxNO_DEFAULT | wxICON_QUESTION, this) != wxYES)
		return;
	parent_->RemoveFrames(old);

	const wxBusyCursor busy;
	path_ = mmp::InsertPath(data, Find(reactant_), pointsSpin_->GetValue(),
							static_cast<mmp::PathKind>(kindChoice_->GetSelection()),
							*parent_->GetPrefs());
	const auto structure = [](const Frame & frame) {
		Structure made;
		for (const mpAtom & atom : frame.GetAtoms()) {
			made.types.push_back(atom.GetType());
			made.places.push_back(atom.Position);
		}
		return made;
	};
	pathStart_ = structure(*reactant_);
	pathEnd_ = structure(*product_);
	parent_->SetHighliteMode(false);
	parent_->ResetAllWindows();
	parent_->Dirtify();
	ShowMessage(_("The structure half way is shown. Move the slider to where the bonds that break "
				  "and form are both stretched, as the transition state is likely to have them."));
}

void TransitionStateDialog::OnSlider(wxCommandEvent & WXUNUSED(event)) {
	const long first = Find(reactant_);
	if (first < 0 || FramesBetween() == 0) return;
	ShowFrame(parent_->GetData()->GetFrame(first + slider_->GetValue()));
}

void TransitionStateDialog::OnSaddleSearch(wxCommandEvent & WXUNUSED(event)) {
	parent_->SetUpSaddleSearch();
}

void TransitionStateDialog::OnClose(wxCommandEvent & WXUNUSED(event)) {
	parent_->CloseTransitionStateWindow();
}

void TransitionStateDialog::OnCloseWindow(wxCloseEvent & WXUNUSED(event)) {
	parent_->CloseTransitionStateWindow();
}
