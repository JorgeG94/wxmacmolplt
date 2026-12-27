/*
 * The "Confirm Transition State" window of a document, which goes on where Transition
 * State Setup ends: the input of the saddle point search and its frequencies, the result
 * read back into the document, and whether its imaginary mode connects the reactant and the
 * product. The structures are frames of the document. How a mode is judged is in
 * TransitionStateCheck.h.
 */

#ifndef CONFIRMTRANSITIONDIALOG_H
#define CONFIRMTRANSITIONDIALOG_H

#include "TransitionStateCheck.h"

#include <wx/wx.h>

#include <vector>

class MolDisplayWin;
class wxListCtrl;

class ConfirmTransitionDialog : public wxFrame {
public:
	/// parent owns the window and must outlive it.
	explicit ConfirmTransitionDialog(MolDisplayWin * parent);

	/// Takes these frames of the document as the reactant and the product.
	void SetEnds(const Frame * reactant, const Frame * product);

	/// Finds the frames again and shows them. Call after anything that adds, removes or
	/// changes frames or shows another one.
	void FrameChanged();
	void UpdateWindowTitle();

private:
	void CreateMenus();
	void CreateControls();
	void CreateEndControls(wxSizer * sizer);
	void CreateSearchControls(wxSizer * sizer);
	void CreateResultControls(wxSizer * sizer);
	void CreateModeControls(wxSizer * sizer);

	/// Why the ends cannot be compared with anything; empty if they can.
	wxString EndsProblem() const;
	/// Why the transition state's modes cannot be compared with the ends; empty if they can.
	wxString ModeProblem() const;
	/// The mode picked, a number in the transition state's list; -1 for none.
	long Mode() const;
	/// What the imaginary modes and the comparison mean, in short and in full.
	wxString Headline(const mmp::ModeCheck & check) const;
	wxString Explanation(const mmp::ModeCheck & check) const;
	wxString ModeName(long mode) const;
	wxString BondName(const mmp::BondChange & bond) const;

	/// Enables what applies and shows the state of every step.
	void ShowState();
	void ShowCheck();
	void ShowMessage(const wxString & message);
	void ShowFrame(const Frame * frame);
	/// Finds the imaginary modes of the transition state and picks the largest.
	void FindModes();
	/// Shows the transition state with the arrows of the mode picked, towards the product.
	void ShowMode();
	void SetTransition(const Frame * frame, bool made);

	void OnUseAsReactant(wxCommandEvent & event);
	void OnUseAsProduct(wxCommandEvent & event);
	void OnSaddleSearch(wxCommandEvent & event);
	void OnOpenResult(wxCommandEvent & event);
	void OnUseAsTransition(wxCommandEvent & event);
	void OnFrequencies(wxCommandEvent & event);
	void OnAnimate(wxCommandEvent & event);
	void OnClose(wxCommandEvent & event);
	void OnCloseWindow(wxCloseEvent & event);

	MolDisplayWin * parent_;

	wxPanel * panel_ = nullptr;
	wxStaticText * reactantText_ = nullptr;
	wxStaticText * productText_ = nullptr;
	wxButton * showReactant_ = nullptr;
	wxButton * useAsReactant_ = nullptr;
	wxButton * showProduct_ = nullptr;
	wxButton * useAsProduct_ = nullptr;
	wxStaticText * searchText_ = nullptr;
	wxButton * saddleSearch_ = nullptr;
	wxStaticText * resultText_ = nullptr;
	wxButton * openResult_ = nullptr;
	wxButton * useAsTransition_ = nullptr;
	wxButton * frequencies_ = nullptr;
	wxChoice * modeChoice_ = nullptr;
	wxButton * showMode_ = nullptr;
	wxButton * animate_ = nullptr;
	wxStaticText * verdictLabel_ = nullptr;
	wxStaticText * verdictText_ = nullptr;
	wxListCtrl * bondList_ = nullptr;
	wxStaticText * message_ = nullptr; ///< what the last step did or why it did not

	/*
	 * Frames of the document, which owns them; null for none. FrameChanged forgets those that
	 * are gone, so they are only used after it or FrameIndex.
	 */
	const Frame * reactant_ = nullptr;
	const Frame * product_ = nullptr;
	const Frame * guess_ = nullptr; ///< the frame the last search was set up from
	const Frame * transition_ = nullptr;
	/// The transition state's frame was read here, so the next result replaces it.
	bool transitionMade_ = false;
	std::vector<long> modes_; ///< the imaginary ones, the entries of modeChoice_
};

#endif
