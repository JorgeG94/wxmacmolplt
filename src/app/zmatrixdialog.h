/*
 * The "Z-Matrix" window of a document: the atoms of the current frame by bond length,
 * angle and dihedral. At the top an atom can be added to the one selected; the table
 * edits the atoms there are; below it the dihedral of the selected atom can be turned.
 * The atoms the selected one is placed from are ringed in the molecule window, in the
 * colors of their columns. What the edits do is in ZMatrix.h.
 */

#ifndef ZMATRIXDIALOG_H
#define ZMATRIXDIALOG_H

#include "ZMatrix.h"

#include <wx/wx.h>

#include <array>
#include <functional>
#include <optional>
#include <vector>

class MolDisplayWin;
class wxGrid;
class wxGridEvent;
class wxGridRangeSelectEvent;

class ZMatrixDialog : public wxFrame {
public:
	/// parent owns the window and must outlive it.
	explicit ZMatrixDialog(MolDisplayWin * parent);

	/// Reads the current frame again. Call after anything that changes the frame or its atoms.
	void FrameChanged();
	/// Follows the atoms selected in the frame. Call after another window changed them.
	void SelectionChanged();
	void UpdateWindowTitle();

private:
	/// The cells, made from the z-matrix as the grid asks for them, so thousands of atoms
	/// cost no more than a few.
	class Table;

	void CreateMenus();
	void CreateControls();
	void CreateAddControls(wxSizer * sizer);
	void CreateTurnControls(wxSizer * sizer);

	wxString AtomName(long atom) const;
	/// The atom meant by "3" or "O3", from 0; nullopt if there is none.
	std::optional<long> ParseAtom(const wxString & text) const;
	/// The element meant by "O" or "8"; nullopt if there is none.
	std::optional<int> ParseElement(const wxString & text) const;
	/// A length (part 0), angle (1) or dihedral (2) that can be used; else nullopt, and
	/// the reason is shown.
	std::optional<double> ParseValue(const wxString & text, int part);

	wxString CellText(long atom, int column) const;
	/// Carries out what was typed into a cell, or says why it cannot.
	void EditCell(long atom, int column, const wxString & text);
	/// Makes a change that can be undone, and has every window show it.
	void Change(const std::function<void()> & change);
	void SetInternal(long atom, int part, double value);

	/// The only selected atom, or -1.
	long SelectedAtom() const;
	/// Zooms out if the molecule has outgrown the window.
	void ShowWholeMolecule(float sizeBefore);
	void SelectAtoms(const std::vector<long> & atoms);
	/// Takes over the rows selected in the grid.
	void ApplyRowSelection();
	/// Shows what depends on the selection: the rings, the dihedral and the new atom.
	void ShowSelection();
	void ShowTurn();
	void SuggestNewAtom();
	void ShowSummary();
	void ShowMessage(const wxString & message);

	void OnAdd(wxCommandEvent & event);
	void OnElement(wxCommandEvent & event);
	void OnSlider(wxCommandEvent & event);
	void OnSliderDone(wxScrollEvent & event);
	void OnTurnText(wxCommandEvent & event);
	void OnChooseReferences(wxCommandEvent & event);
	void OnPaste(wxCommandEvent & event);
	void OnCopy(wxCommandEvent & event);
	void OnGridSelection();
	void OnClose(wxCommandEvent & event);
	void OnCloseWindow(wxCloseEvent & event);

	MolDisplayWin * parent_;

	wxPanel * panel_ = nullptr;
	wxComboBox * elementBox_ = nullptr;
	std::array<wxTextCtrl *, 3> referenceTexts_ = {};
	std::array<wxTextCtrl *, 3> valueTexts_ = {};
	wxButton * addButton_ = nullptr;
	wxGrid * grid_ = nullptr;
	Table * table_ = nullptr; ///< owned by grid_
	wxStaticText * turnLabel_ = nullptr;
	wxSlider * turnSlider_ = nullptr;
	wxTextCtrl * turnText_ = nullptr;
	wxButton * chooseButton_ = nullptr;
	wxButton * copyButton_ = nullptr;
	wxStaticText * summary_ = nullptr;
	wxStaticText * message_ = nullptr; ///< why the last entry was not used, or a warning

	std::vector<long> picked_;      ///< the selected atoms, in the order they were selected
	bool selecting_ = false;        ///< the window itself is changing the selection
	bool selectionPending_ = false; ///< ApplyRowSelection is queued
	bool turning_ = false;          ///< the slider is being dragged: one step to undo
};

#endif
