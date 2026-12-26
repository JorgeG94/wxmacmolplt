/*
 * The "Spectra" window of a document: the UV-vis and NMR spectra of the
 * current frame, from its SpectrumData. Which spectra it offers follows from
 * the data; nothing of it is saved with the preferences.
 */

#ifndef SPECTRADIALOG_H
#define SPECTRADIALOG_H

#include "Spectrum.h"

#include <wx/wx.h>

#include <map>
#include <vector>

class Frame;
class MolDisplayWin;
class wxMolGraph;

class SpectraDialog : public wxFrame {
public:
	/// parent owns the window and must outlive it.
	explicit SpectraDialog(MolDisplayWin * parent);

	/// Reads the data of the current frame again. Call after anything that
	/// changes the frame or its atoms.
	void FrameChanged();
	/// Follows the atoms selected in the molecule window.
	void SelectionChanged();
	void UpdateWindowTitle();

private:
	enum class Kind { UvVis, Nmr };

	void CreateMenus();
	void CreateControls();
	/// Fills the list and the plot for the chosen spectrum.
	void Rebuild();
	void RebuildUvVis(const mmp::SpectrumData & data);
	void RebuildNmr(const Frame & frame);
	/// Draws the curve below the sticks, both on the x values given.
	void Plot(const std::vector<mmp::PlotPoint> & curve,
			  const std::vector<mmp::PlotPoint> & sticks);
	/// Puts the element's width and reference into their fields.
	void ShowElementSettings();
	void ShowCouplings();
	void HighlightRow(int row);
	/// Rings the atoms of the line highlighted in the list in the molecule window.
	void UpdateHalos();
	/// Selects the atoms of a line of the NMR spectrum in the molecule window.
	void SelectLine(int row);
	Kind CurrentKind() const;
	int CurrentElement() const; ///< atomic number; 0 without one
	const Frame & CurrentFrame() const;
	wxString AtomName(long atom) const;

	void OnSpectrumChoice(wxCommandEvent & event);
	void OnAxisOrWidth(wxCommandEvent & event);
	void OnElementChoice(wxCommandEvent & event);
	void OnNmrSettings(wxCommandEvent & event);
	void OnListSelected(wxCommandEvent & event);
	void OnGraphClick(wxCommandEvent & event);
	void OnCopy(wxCommandEvent & event);
	void OnClose(wxCommandEvent & event);
	void OnCloseWindow(wxCloseEvent & event);

	MolDisplayWin * parent_;

	wxPanel * panel_ = nullptr;
	wxChoice * spectrumChoice_ = nullptr;
	wxSizer * uvControls_ = nullptr;
	wxSizer * nmrControls_ = nullptr;
	wxSizer * couplingBox_ = nullptr;
	wxChoice * axisChoice_ = nullptr;
	wxTextCtrl * fwhmText_ = nullptr;
	wxChoice * elementChoice_ = nullptr;
	wxTextCtrl * widthText_ = nullptr;
	wxTextCtrl * referenceText_ = nullptr;
	wxListBox * list_ = nullptr;
	wxListBox * couplingList_ = nullptr;
	wxStaticText * note_ = nullptr;
	wxMolGraph * graph_ = nullptr;

	std::vector<Kind> kinds_;   ///< the entries of spectrumChoice_
	std::vector<int> elements_; ///< the entries of elementChoice_
	/// What the user entered, per element (atomic number).
	std::map<int, wxString> widths_;
	std::map<int, wxString> references_;
	std::vector<mmp::NmrLine> lines_; ///< the rows of list_ for NMR
	std::vector<int> stickOfRow_;     ///< the plot's stick for each row of list_
	std::vector<int> rowOfStick_;
};

#endif
