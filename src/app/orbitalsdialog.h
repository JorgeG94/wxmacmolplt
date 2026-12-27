/*
 * The "Orbitals" window of a document: the molecular orbitals of the current
 * frame, ordered by energy. Selecting one draws it in the molecule window.
 *
 * The orbital is an ordinary 3D orbital surface of the frame, so the Surfaces
 * window can change its other settings. The frame owns it and the Surfaces
 * window can delete it, so this window looks it up each time.
 */

#ifndef ORBITALSDIALOG_H
#define ORBITALSDIALOG_H

#include "OrbitalLevels.h"

#include <wx/wx.h>
#include <wx/listctrl.h>

#include <vector>

class MolDisplayWin;
class OrbitalRec;
class Orb3DSurface;

class OrbitalsDialog : public wxFrame {
public:
	/// parent owns the window and must outlive it. Draws the HOMO, unless the
	/// frame already shows an orbital.
	explicit OrbitalsDialog(MolDisplayWin * parent);

	/// Reads the orbitals of the current frame again. Call after anything that
	/// changes the frame, its orbitals or its surfaces. Draws nothing.
	void FrameChanged();
	void UpdateWindowTitle();

private:
	/// A virtual list: only the rows on screen are filled.
	class List;

	void CreateMenus();
	void CreateControls();

	/// The set chosen; null when the frame has none.
	const OrbitalRec * OrbitalSet() const;
	/// The surface this window draws in the current frame, known by its label;
	/// null when there is none.
	Orb3DSurface * FindSurface();
	/// Sets the choice of set and spin and the list from the frame.
	void FillSets();
	void FillLevels();
	/// Sets the controls from the surface, and the list's selection.
	void ShowSurfaceState();
	/// The row of an entry of levels_: the highest energy is on top.
	long RowOf(std::size_t level) const;
	std::size_t LevelOf(long row) const { return static_cast<std::size_t>(RowOf(0) - row); }
	long SelectedRow() const;
	/// Selects the row, without drawing it.
	void SelectRow(long row);
	/// Selects the orbital this many LUMO+n / HOMO-n steps from the HOMO.
	void GoToFrontier(int frontier);
	void GoToRow(long row);
	wxString RowText(long row, long column) const;

	/// Draws the selected orbital, with a new surface if there is none.
	void DrawSelected();
	/// Computes what changed of the surface and redraws.
	void Compute(Orb3DSurface & surface, bool newGrid);
	void SetIsovalue(double value);
	void ShowStatus(const Orb3DSurface * surface);

	void OnSelected(wxListEvent & event);
	void OnSet(wxCommandEvent & event);
	void OnSpin(wxCommandEvent & event);
	void OnSlider(wxCommandEvent & event);
	void OnIsovalueEntered(wxCommandEvent & event);
	void OnStyle(wxCommandEvent & event);
	void OnSwapColors(wxCommandEvent & event);
	void OnShow(wxCommandEvent & event);
	void OnActivate(wxActivateEvent & event);
	void OnClose(wxCommandEvent & event);
	void OnCloseWindow(wxCloseEvent & event);

	MolDisplayWin * parent_;

	wxPanel * panel_ = nullptr;
	wxStaticText * setLabel_ = nullptr;
	wxChoice * setChoice_ = nullptr;
	wxRadioBox * spinBox_ = nullptr;
	List * list_ = nullptr;
	wxStaticText * gapText_ = nullptr;
	wxButton * previousButton_ = nullptr;
	wxButton * homoButton_ = nullptr;
	wxButton * lumoButton_ = nullptr;
	wxButton * nextButton_ = nullptr;
	wxSlider * isovalueSlider_ = nullptr;
	wxTextCtrl * isovalueText_ = nullptr;
	wxRadioBox * styleBox_ = nullptr;
	wxCheckBox * swapCheck_ = nullptr;
	wxCheckBox * showCheck_ = nullptr;
	wxButton * moreButton_ = nullptr;
	wxStaticText * status_ = nullptr;

	mmp::OrbitalLevels levels_;
	bool hasSymmetries_ = false;
	bool selecting_ = false;       ///< the list is being set by the window itself
	bool drawPending_ = false;     ///< DrawSelected is queued
	bool isovaluePending_ = false; ///< a change of the slider is queued
};

#endif
