/*
 * The "Fragments" window of a document. The top divides the current frame into
 * fragments (FrameFragmenter.h) or removes them, which changes the document.
 * Below are the fragments of the frame's fragmentation
 * (MoleculeData::GetFragmentation). The rows selected are the fragments the
 * molecule window shows alone, which is view state.
 */

#ifndef FRAGMENTSDIALOG_H
#define FRAGMENTSDIALOG_H

#include "Fragmentation.h"
#include "Fragmenter.h"

#include <wx/wx.h>
#include <wx/listctrl.h>

#include <memory>
#include <optional>
#include <utility>
#include <vector>

class MolDisplayWin;
class wxSpinCtrl;

class FragmentsDialog : public wxFrame {
public:
	/// parent owns the window and must outlive it.
	explicit FragmentsDialog(MolDisplayWin * parent);

	/// Reads the fragments of the current frame again. Call after anything that
	/// changes the frame, its atoms, bonds or fragments.
	void FrameChanged();
	void UpdateWindowTitle();

private:
	/// A virtual list: only the rows on screen are ever filled, so thousands
	/// of fragments cost no more than a few.
	class List;

	/// What one row shows.
	struct Row {
		long cutBonds = 0;
		int swatch = 0; ///< index in the list's images
	};

	void CreateMenus();
	void CreateControls();
	void CreateFragmenterControls(wxSizer * sizer);
	/// Enables what applies to the chosen way of dividing and to the frame.
	void ShowFragmenterState();
	/// The controls read into options; nullopt, with the reason on show, when
	/// one holds no number.
	std::optional<mmp::FragmenterOptions> ReadOptions();
	void FillSummary();
	wxString RowText(long row, long column) const;
	wxString AtomName(long atom) const;
	/// Selects the rows of the fragments the molecule window shows alone.
	void SelectPicked();
	/// Shows alone the fragments of the selected rows.
	void ApplySelection();

	void OnDivide(wxCommandEvent & event);
	void OnFragment(wxCommandEvent & event);
	void OnRemove(wxCommandEvent & event);
	void OnSelectionChanged(wxListEvent & event);
	void OnClose(wxCommandEvent & event);
	void OnCloseWindow(wxCloseEvent & event);

	MolDisplayWin * parent_;

	wxPanel * panel_ = nullptr;
	wxChoice * divideChoice_ = nullptr;
	wxSpinCtrl * sizeSpin_ = nullptr;
	wxCheckBox * cutCheck_ = nullptr;
	wxCheckBox * groupCheck_ = nullptr;
	wxSpinCtrl * countSpin_ = nullptr;
	wxChoice * closeChoice_ = nullptr;
	wxCheckBox * polarCheck_ = nullptr;
	wxTextCtrl * totalChargeText_ = nullptr;
	wxTextCtrl * chargesText_ = nullptr;
	wxTextCtrl * multiplicitiesText_ = nullptr;
	wxCheckBox * openShellCheck_ = nullptr;
	wxButton * fragmentButton_ = nullptr;
	wxButton * removeButton_ = nullptr;
	wxTextCtrl * notesText_ = nullptr; ///< why nothing was done, or what to know of the result

	List * list_ = nullptr;
	wxStaticText * totals_ = nullptr;
	wxStaticText * warning_ = nullptr;

	mmp::Fragmentation fragmentation_;
	std::vector<Row> rows_;
	std::pair<long, long> shownFrame_; ///< its number and its number of atoms
	/// The fragmentation is one an input deck gave, so it has charges and
	/// multiplicities; FMO ids do not.
	bool hasCharges_ = false;
	bool selecting_ = false;        ///< the list is being set by the window itself
	bool selectionPending_ = false; ///< ApplySelection is queued
};

#endif
