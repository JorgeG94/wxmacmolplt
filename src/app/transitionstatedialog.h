/*
 * The "Transition State Setup" window of a document, a workflow in four steps: the
 * reactant, the product, the path between them, and the structure of the path that is the
 * guess, which goes to the Input Builder for a saddle point search. Reactant, product and
 * path are frames of the document. What the steps do is in ReactionPath.h.
 */

#ifndef TRANSITIONSTATEDIALOG_H
#define TRANSITIONSTATEDIALOG_H

#include "ReactionPath.h"

#include <wx/wx.h>

#include <vector>

class MolDisplayWin;
class wxSpinCtrl;

class TransitionStateDialog : public wxFrame {
public:
	/// parent owns the window and must outlive it.
	explicit TransitionStateDialog(MolDisplayWin * parent);

	/// Finds the frames again and shows them. Call after anything that adds, removes or
	/// changes frames or shows another one.
	void FrameChanged();
	/// Follows the atoms selected in the frame. Call after another window changed them.
	void SelectionChanged();
	void UpdateWindowTitle();
	/// The frames the workflow goes between; null for none.
	const Frame * Reactant() const { return reactant_; }
	const Frame * Product() const { return product_; }

private:
	/// Which atoms were where when the path was made.
	struct Structure {
		std::vector<short> types;
		std::vector<CPoint3D> places;
	};

	void CreateMenus();
	void CreateControls();
	void CreateReactantControls(wxSizer * sizer);
	void CreateProductControls(wxSizer * sizer);
	void CreatePathControls(wxSizer * sizer);
	void CreateGuessControls(wxSizer * sizer);

	/// The place of the frame in the document, from 0; -1 if it is not there.
	long Find(const Frame * frame) const;
	/// The frames between the reactant and the product; 0 without both in that order.
	long FramesBetween() const;
	/// Whether the reactant or the product is no longer what the path was made from.
	bool PathIsStale() const;
	bool CanCleanUp(const Frame * frame) const;
	/// Why no path can be made; empty if one can.
	wxString PathProblem() const;
	wxString ChangesText() const;
	wxString GuessText() const;

	/// Enables what applies and shows the state of every step.
	void ShowState();
	void ShowBondChoice();
	void ShowMessage(const wxString & message);

	void ShowFrame(const Frame * frame);
	/// Puts atoms and bonds into the product's frame, or a new one after the reactant.
	void SetProduct(const Frame & source, bool copied);
	/// Gives the product's atoms the order of the reactant's.
	void MatchProduct();
	void CleanUp(const Frame * frame);

	void OnUseAsReactant(wxCommandEvent & event);
	void OnDraw(wxCommandEvent & event);
	void OnCopyReactant(wxCommandEvent & event);
	void OnDrawProduct(wxCommandEvent & event);
	void OnOpenProduct(wxCommandEvent & event);
	void OnUseAsProduct(wxCommandEvent & event);
	void OnBond(wxCommandEvent & event);
	void OnMakePath(wxCommandEvent & event);
	void OnSlider(wxCommandEvent & event);
	void OnSaddleSearch(wxCommandEvent & event);
	void OnClose(wxCommandEvent & event);
	void OnCloseWindow(wxCloseEvent & event);

	MolDisplayWin * parent_;

	wxPanel * panel_ = nullptr;
	wxStaticText * reactantText_ = nullptr;
	wxButton * showReactant_ = nullptr;
	wxButton * useAsReactant_ = nullptr;
	wxButton * cleanReactant_ = nullptr;
	wxStaticText * productText_ = nullptr;
	wxButton * copyReactant_ = nullptr;
	wxButton * drawProduct_ = nullptr;
	wxButton * openProduct_ = nullptr;
	wxButton * useAsProduct_ = nullptr;
	wxStaticText * bondLabel_ = nullptr;
	wxChoice * bondChoice_ = nullptr;
	wxButton * showProduct_ = nullptr;
	wxButton * cleanProduct_ = nullptr;
	wxButton * matchProduct_ = nullptr;
	wxStaticText * changesText_ = nullptr;
	wxSpinCtrl * pointsSpin_ = nullptr;
	wxChoice * kindChoice_ = nullptr;
	wxButton * makePath_ = nullptr;
	wxStaticText * pathText_ = nullptr;
	wxSlider * slider_ = nullptr;
	wxStaticText * guessText_ = nullptr;
	wxButton * saddleSearch_ = nullptr;
	wxButton * confirm_ = nullptr;
	wxStaticText * message_ = nullptr; ///< what the last step did or why it did not

	/*
	 * Frames of the document, which owns them; null for none. FrameChanged forgets those that
	 * are gone, so they are only used after it or Find.
	 */
	const Frame * reactant_ = nullptr;
	const Frame * product_ = nullptr;
	std::vector<const Frame *> path_; ///< made here, so they may be replaced
	/// The product's frame was made here, so it may be filled again.
	bool productMade_ = false;
	Structure pathStart_, pathEnd_; ///< the ends when the path was made
};

#endif
