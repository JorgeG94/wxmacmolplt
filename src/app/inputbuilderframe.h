/*
 * The "Input Builder" window of a document. A choice at its top picks the
 * program the input is for, and below it is the builder for that program:
 * InputBuilderWindow for GAMESS, ProgramInputDialog for metalquicha and terco.
 * A builder is made when first shown and lives as long as the window, so
 * switching loses nothing. The window owns the menus and every way of closing.
 */

#ifndef INPUTBUILDERFRAME_H
#define INPUTBUILDERFRAME_H

#include <wx/wx.h>

class InputBuilderWindow;
class MolDisplayWin;
class ProgramInputDialog;

class InputBuilderFrame : public wxFrame {
public:
	/// parent owns the window and must outlive it.
	explicit InputBuilderFrame(MolDisplayWin * parent);

	/// Call after anything that changes the molecule's frame or its atoms.
	void FrameChanged();
	/// Sets every builder, also one shown later, to search for a transition state and
	/// compute its frequencies.
	void SetUpSaddleSearch();
	/// Sets every builder, also one shown later, to compute frequencies.
	void SetUpFrequencies();
	/// Call when the molecule's file name changes.
	void UpdateWindowTitle();
	/**
	 * To call before the window is closed. With a program running it asks, when
	 * canVeto, whether to stop it: false keeps the window and the run, true has
	 * ended the run.
	 */
	bool ConfirmClose(bool canVeto);
	/// The GAMESS builder has changed what it needs to be shown whole.
	void GamessFitted();

private:
	/// The entries of the choice.
	enum Choice { kGamess, kMetalquicha, kTerco };
	enum class Preset { None, SaddleSearch, Frequencies };

	void Choose(Choice choice);
	bool GamessShown() const;
	/// Sets a builder, InputBuilderWindow or ProgramInputDialog, to preset_.
	template <class Builder> void ApplyPreset(Builder & builder) const;
	void SetMenus(bool gamess);
	/// Sizes the window to wanted, or, when that is not given, as the builder
	/// on show wants to be; never smaller than it needs.
	void Resize(wxSize wanted);

	void OnChoice(wxCommandEvent & event);
	void OnSave(wxCommandEvent & event);
	void OnEdit(wxCommandEvent & event);
	void OnClose(wxCommandEvent & event);
	void OnUpdateSave(wxUpdateUIEvent & event);
	void OnUpdateEdit(wxUpdateUIEvent & event);
	void OnCloseWindow(wxCloseEvent & event);
	void OnActivate(wxActivateEvent & event);

	MolDisplayWin * molecule_;
	Preset preset_ = Preset::None; ///< also for builders not made yet
	wxChoice * choice_ = nullptr;
	InputBuilderWindow * gamess_ = nullptr;
	ProgramInputDialog * programs_ = nullptr;
	/// The window's size when each builder was last left.
	wxSize gamessSize_ = wxDefaultSize;
	wxSize programsSize_ = wxDefaultSize;
};

#endif
