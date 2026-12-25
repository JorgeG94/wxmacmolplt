/*
 * The "Fragments" window of a document: the fragments of the current frame's
 * fragmentation (MoleculeData::GetFragmentation). The rows selected are the
 * fragments the molecule window shows alone. That is view state: nothing here
 * changes the document.
 */

#ifndef FRAGMENTSDIALOG_H
#define FRAGMENTSDIALOG_H

#include "Fragmentation.h"

#include <wx/wx.h>
#include <wx/listctrl.h>

#include <memory>
#include <vector>

class MolDisplayWin;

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
	void FillSummary();
	wxString RowText(long row, long column) const;
	wxString AtomName(long atom) const;
	/// Selects the rows of the fragments the molecule window shows alone.
	void SelectPicked();
	/// Shows alone the fragments of the selected rows.
	void ApplySelection();

	void OnSelectionChanged(wxListEvent & event);
	void OnClose(wxCommandEvent & event);
	void OnCloseWindow(wxCloseEvent & event);

	MolDisplayWin * parent_;

	wxPanel * panel_ = nullptr;
	List * list_ = nullptr;
	wxStaticText * totals_ = nullptr;
	wxStaticText * warning_ = nullptr;

	mmp::Fragmentation fragmentation_;
	std::vector<Row> rows_;
	/// The fragmentation is one an input deck gave, so it has charges and
	/// multiplicities; FMO ids do not.
	bool hasCharges_ = false;
	bool selecting_ = false;        ///< the list is being set by the window itself
	bool selectionPending_ = false; ///< ApplySelection is queued
};

#endif
