/////////////////////////////////////////////////////////////////////////////
// Name:        selectfiletype.cpp
// Purpose:     
// Author:      Brett Bode
// Created:     Sat  3 Sep 20:35:29 2016
// Copyright:   (c) 2016 Iowa State University
// Licence:     See the LICENSE file in the top level directory
/////////////////////////////////////////////////////////////////////////////


// For compilers that support precompilation, includes "wx/wx.h".
#include "wx/wxprec.h"


#include "wx/wx.h"

////@begin includes
////@end includes

#include "selectfiletype.h"
#include "BFiles.h"

////@begin XPM images
////@end XPM images

namespace {

/* The label of each file type, NULL past the last one. The choice's index is
 * used as the TextFileType, so the list is built from the enum. There is no
 * default case: a new type without a label does not compile (-Werror=switch).
 */
const char * FileTypeName(TextFileType type) {
	switch (type) {
		case kUnknown:
			return wxTRANSLATE("Unknown");
		case kMolType:
			return wxTRANSLATE("MolPlt File");
		case kGAMESSlogType:
			return wxTRANSLATE("GAMESS log File");
		case kGAMESSIRCType:
			return wxTRANSLATE("GAMESS IRC File");
		case kGAMESSDRCType:
			return wxTRANSLATE("GAMESS DRC File");
		case kGAMESSTRJType:
			return wxTRANSLATE("GAMESS TRJ File");
		case kGAMESSInputType:
			return wxTRANSLATE("GAMESS Input File");
		case kXYZType:
			return wxTRANSLATE("XYZ File");
		case kPDBType:
			return wxTRANSLATE("PDB File");
		case kMDLMolFile:
			return wxTRANSLATE("MDL Mol File");
		case CMLFile:
			return wxTRANSLATE("CML File");
		case MolDenFile:
			return wxTRANSLATE("MolDen File");
		case MolekelFile:
			return wxTRANSLATE("Molekel File");
		case MOPACarcFile:
			return wxTRANSLATE("MOPAC arc File");
		case MOPACmopFile:
			return wxTRANSLATE("MPOAC mop File");
		case kMqcInputType:
			return wxTRANSLATE("metalquicha Input File");
		case kMqcOutputType:
			return wxTRANSLATE("metalquicha Output File");
		case kMqcOptimizationType:
			return wxTRANSLATE("metalquicha Optimization File");
		case kTercoInputType:
			return wxTRANSLATE("terco Input File");
		case kTercoOutputType:
			return wxTRANSLATE("terco Output File");
		case kGamessResultsType:
			return wxTRANSLATE("GAMESS Results File (JSON)");
	}
	return NULL;
}

} // namespace

/*!
 * SelectFileType type definition
 */

IMPLEMENT_DYNAMIC_CLASS( SelectFileType, wxDialog )


/*!
 * SelectFileType event table definition
 */

BEGIN_EVENT_TABLE( SelectFileType, wxDialog )

////@begin SelectFileType event table entries
	EVT_CHOICE( ID_FILETYPECHOICE, SelectFileType::OnFiletypechoiceSelected )
	EVT_UPDATE_UI( wxID_OK, SelectFileType::OnOkUpdate )
////@end SelectFileType event table entries

END_EVENT_TABLE()


/*!
 * SelectFileType constructors
 */

SelectFileType::SelectFileType()
{
	Init();
}

SelectFileType::SelectFileType( wxWindow* parent, wxWindowID id, const wxString& caption, const wxPoint& pos, const wxSize& size, long style )
{
	Init();
	Create(parent, id, caption, pos, size, style);
}


/*!
 * SelectFileType creator
 */

bool SelectFileType::Create( wxWindow* parent, wxWindowID id, const wxString& caption, const wxPoint& pos, const wxSize& size, long style )
{
////@begin SelectFileType creation
	SetExtraStyle(wxWS_EX_VALIDATE_RECURSIVELY|wxWS_EX_BLOCK_EVENTS);
	wxDialog::Create( parent, id, caption, pos, size, style );

	CreateControls();
	if (GetSizer())
	{
		GetSizer()->SetSizeHints(this);
	}
	Centre();
////@end SelectFileType creation
	return true;
}


/*!
 * SelectFileType destructor
 */

SelectFileType::~SelectFileType()
{
////@begin SelectFileType destruction
////@end SelectFileType destruction
}


/*!
 * Member initialisation
 */

void SelectFileType::Init()
{
////@begin SelectFileType member initialisation
	mFileText = NULL;
	mFileType = NULL;
////@end SelectFileType member initialisation
}


/*!
 * Control creation for SelectFileType
 */

void SelectFileType::CreateControls()
{    
////@begin SelectFileType content construction
	SelectFileType* itemDialog1 = this;

	wxBoxSizer* itemBoxSizer2 = new wxBoxSizer(wxVERTICAL);
	itemDialog1->SetSizer(itemBoxSizer2);

	wxStaticText* itemStaticText3 = new wxStaticText( itemDialog1, wxID_STATIC, _("Unable to automatically determine the file type. You may use the file type selector below to manually choose a file type and proceed to parse the file or cancel. All files should be plain ASCII text files!"), wxDefaultPosition, wxDefaultSize, 0 );
	itemStaticText3->Wrap(500);
	itemBoxSizer2->Add(itemStaticText3, 0, wxALIGN_CENTER_HORIZONTAL|wxALL, 5);

	mFileText = new wxTextCtrl( itemDialog1, ID_FILEDISPLAYTEXTCTRL, wxEmptyString, wxDefaultPosition, wxSize(-1, 300), wxTE_MULTILINE|wxTE_READONLY );
	itemBoxSizer2->Add(mFileText, 0, wxGROW|wxALL, 5);

	wxBoxSizer* itemBoxSizer5 = new wxBoxSizer(wxHORIZONTAL);
	itemBoxSizer2->Add(itemBoxSizer5, 0, wxALIGN_CENTER_HORIZONTAL|wxALL, 5);

	wxStaticText* itemStaticText6 = new wxStaticText( itemDialog1, wxID_STATIC, _("File type:"), wxDefaultPosition, wxDefaultSize, 0 );
	itemBoxSizer5->Add(itemStaticText6, 0, wxALIGN_CENTER_VERTICAL|wxALL, 5);

	wxArrayString mFileTypeStrings;
	for (int i = 0; const char * name = FileTypeName(static_cast<TextFileType>(i)); i++)
		mFileTypeStrings.Add(wxGetTranslation(name));
	mFileType = new wxChoice( itemDialog1, ID_FILETYPECHOICE, wxDefaultPosition, wxDefaultSize, mFileTypeStrings, 0 );
	itemBoxSizer5->Add(mFileType, 0, wxALIGN_CENTER_VERTICAL|wxALL, 5);

	wxBoxSizer* itemBoxSizer8 = new wxBoxSizer(wxHORIZONTAL);
	itemBoxSizer2->Add(itemBoxSizer8, 0, wxALIGN_RIGHT|wxALL, 5);

	wxButton* itemButton9 = new wxButton( itemDialog1, wxID_CANCEL, _("Cancel"), wxDefaultPosition, wxDefaultSize, 0 );
	itemBoxSizer8->Add(itemButton9, 0, wxALIGN_CENTER_VERTICAL|wxALL, 5);

	wxButton* itemButton10 = new wxButton( itemDialog1, wxID_OK, _("OK"), wxDefaultPosition, wxDefaultSize, 0 );
	itemBoxSizer8->Add(itemButton10, 0, wxALIGN_CENTER_VERTICAL|wxALL, 5);

////@end SelectFileType content construction
}


/*!
 * Should we show tooltips?
 */

bool SelectFileType::ShowToolTips()
{
	return true;
}

/*!
 * Get bitmap resources
 */

wxBitmap SelectFileType::GetBitmapResource( const wxString& name )
{
	// Bitmap retrieval
////@begin SelectFileType bitmap retrieval
	wxUnusedVar(name);
	return wxNullBitmap;
////@end SelectFileType bitmap retrieval
}

/*!
 * Get icon resources
 */

wxIcon SelectFileType::GetIconResource( const wxString& name )
{
	// Icon retrieval
////@begin SelectFileType icon retrieval
	wxUnusedVar(name);
	return wxNullIcon;
////@end SelectFileType icon retrieval
}


/*!
 * wxEVT_COMMAND_CHOICE_SELECTED event handler for ID_CHOICE
 */

void SelectFileType::OnFiletypechoiceSelected( wxCommandEvent& event )
{
////@begin wxEVT_COMMAND_CHOICE_SELECTED event handler for ID_CHOICE in SelectFileType.
	// Before editing this code, remove the block markers.
	event.Skip();
////@end wxEVT_COMMAND_CHOICE_SELECTED event handler for ID_CHOICE in SelectFileType. 
}


/*!
 * wxEVT_UPDATE_UI event handler for wxID_OK
 */

void SelectFileType::OnOkUpdate( wxUpdateUIEvent& event )
{
	
	event.Enable((mFileType->GetSelection()>=1));
}

