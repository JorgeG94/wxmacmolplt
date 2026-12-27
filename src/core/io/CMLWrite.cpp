/*
 *  (c) 2005 Iowa State University
 *      see the LICENSE file in the top level directory
 */
/* CML file writing routines (split out of CML.cpp) */

#include "Globals.h"
#include "MoleculeData.h"
#include "Frame.h"
#include "BFiles.h"
#include "myFiles.h"
#include "Progress.h"
#include "Prefs.h"
#include "Gradient.h"
#include "BasisSet.h"
#include "GlobalExceptions.h"
#include <iomanip>
#include <limits>

#include <string>
#include <sstream>
#include <string.h>
#include <iomanip>
#include <stdio.h>

#include "XML.hpp"
#include "CML.h"
#include "Internals.h"
#include "Log.h"
#include "InputData.h"
#include "Math3D.h"
#if defined(WIN32)
#undef AddAtom
#endif


//notes on extending CML
//anything can go inside the CML tag.
//Molecule can be extended via scalar, array, matrix, list and metadata
//There appear to be types for atomic basis function, gradient and symmetry, but
//not sure they do what I need.

// --------------------------------------------------------------------------- 


// --------------------------------------------------------------------------- 


// --------------------------------------------------------------------------- 

long MoleculeData::WriteCMLFile(BufferFile * Buffer, WinPrefs * Prefs, WindowData *wData, 
								bool allFrames, bool AllData) {

	PruneUnusedFragments();

		//The CML root is optional in the spec, but I will include here so that
		//I can wrapper multiple Molecule elements to represent different frames
	XMLDocument xDoc(CML_convert(CMLElement), "CML uri");
	XMLElement * xmlRoot = xDoc.getDocumentRoot();
	xmlRoot->addAttribute("xmlns", "http://www.xml-cml.org/schema/cml2/core");
	if (GetDescription() != NULL)
		xmlRoot->addAttribute(CML_convert(titleAttr), GetDescription());
	if (AllData) {	//write out non-CML base items
		//Need: IntCoords, Basis, CurrentFrame, WindowSize, MaxSize, RotationMatrix,
		//		InputOptions, DrawMode/DrawLabels flags, Additional window related info.
		{
			//Add rotation matrix
			std::ostringstream rotbuf;
			Matrix4D tmp;
			CopyMatrix(TotalRotation, tmp);
			tmp[3][0] = Centroid.x;
			tmp[3][1] = Centroid.y;
			tmp[3][2] = Centroid.z;
			for (int i=0; i<4; i++) {
				for (int j=0; j<4; j++) {
					if ((i>0)||(j>0))
						rotbuf << " ";
					rotbuf << tmp[j][i]; 
				}
			}
			XMLElement * rotmat = xmlRoot->addChildElement(CML_convert(MatrixElement),
														 rotbuf.str().c_str());
			rotmat->addAttribute(CML_convert(dataTypeAttr), "xsd:decimal");//required for the matrix XML element
			rotmat->addAttribute(CML_convert(titleAttr), CML_convert(MMP_RotationMatrix));
			rotmat->addAttribute(CML_convert(columnsAttr), "4");
			rotmat->addAttribute(CML_convert(rowsAttr), "4");
		}
		XMLElement * MetaDataListXML = xmlRoot->addChildElement(CML_convert(MetaDataListElement));
		{	// MaxSize
			std::ostringstream rbuf;
			rbuf << MaxSize;
			XMLElement * Ele = MetaDataListXML->addChildElement(CML_convert(MetaDataElement));
			Ele->addAttribute(CML_convert(nameAttr), CML_convert(MMP_MaxSize));
			Ele->addAttribute(CML_convert(contentAttr), rbuf.str().c_str());
		}
		{	// Window Size
			std::ostringstream rbuf;
			rbuf << WindowSize;
			XMLElement * Ele = MetaDataListXML->addChildElement(CML_convert(MetaDataElement));
			Ele->addAttribute(CML_convert(nameAttr), CML_convert(MMP_WindowSize));
			Ele->addAttribute(CML_convert(contentAttr), rbuf.str().c_str());
		}
		{	// Current frame
			std::ostringstream rbuf;
			rbuf << GetCurrentFrame();
			XMLElement * Ele = MetaDataListXML->addChildElement(CML_convert(MetaDataElement));
			Ele->addAttribute(CML_convert(nameAttr), CML_convert(MMP_CurrentFrame));
			Ele->addAttribute(CML_convert(contentAttr), rbuf.str().c_str());
		}
		if (GetDrawMode()) {
			XMLElement * Ele = MetaDataListXML->addChildElement(CML_convert(MetaDataElement));
			Ele->addAttribute(CML_convert(nameAttr), CML_convert(MMP_DrawNormalMode));
			Ele->addAttribute(CML_convert(contentAttr), "true");
		}
		if (GetSpecialAtomDrawMode()) {
			XMLElement * Ele = MetaDataListXML->addChildElement(CML_convert(MetaDataElement));
			Ele->addAttribute(CML_convert(nameAttr), CML_convert(MMP_DrawSpecialAtoms));
			Ele->addAttribute(CML_convert(contentAttr), "true");
		}
		if (ShowAxis()) {
			XMLElement * Ele = MetaDataListXML->addChildElement(CML_convert(MetaDataElement));
			Ele->addAttribute(CML_convert(nameAttr), CML_convert(MMP_ShowAxis));
			Ele->addAttribute(CML_convert(contentAttr), "true");
		}
		if (Prefs->ShowAtomicSymbolLabels()) {
			XMLElement * Ele = MetaDataListXML->addChildElement(CML_convert(MetaDataElement));
			Ele->addAttribute(CML_convert(nameAttr), CML_convert(MMP_ShowAtomLabels));
			Ele->addAttribute(CML_convert(contentAttr), "true");
		}
		if (DrawHLabels()) {
			XMLElement * Ele = MetaDataListXML->addChildElement(CML_convert(MetaDataElement));
			Ele->addAttribute(CML_convert(nameAttr), CML_convert(MMP_LabelHAtoms));
			Ele->addAttribute(CML_convert(contentAttr), "true");
		}
		if (Prefs->ShowAtomNumberLabels()) {
			XMLElement * Ele = MetaDataListXML->addChildElement(CML_convert(MetaDataElement));
			Ele->addAttribute(CML_convert(nameAttr), CML_convert(MMP_ShowAtomNumbers));
			Ele->addAttribute(CML_convert(contentAttr), "true");
		}
		//IntCoords
		if (IntCoords) {
			XMLElement * Ele = MetaDataListXML->addChildElement(CML_convert(MetaDataElement));
			Ele->addAttribute(CML_convert(nameAttr), CML_convert(MMP_InternalCoordinates));
			IntCoords->WriteXML(Ele);
		}
		//BasisSet
		if (Basis) {
			XMLElement * Ele = MetaDataListXML->addChildElement(CML_convert(MetaDataElement));
			Ele->addAttribute(CML_convert(nameAttr), CML_convert(MMP_BasisSet));
			Basis->WriteXML(Ele);
		}
		//List of Effective Fragment names
		if (FragmentNames.size() > 0) {
			XMLElement * Ele = MetaDataListXML->addChildElement(CML_convert(MetaDataElement));
			Ele->addAttribute(CML_convert(nameAttr), CML_convert(MMP_FragmentNameList));
			for (unsigned int i=0; i<FragmentNames.size(); i++) {
				/*XMLElement * FN = */ Ele->addChildElement(kFRAGNAMEXML, FragmentNames[i].c_str());
			}
		}

		// List of effective fragment definitions.
		if (FragmentNames.size() > 0) {
			XMLElement *Ele = MetaDataListXML->addChildElement(CML_convert(MetaDataElement));
			Ele->addAttribute(CML_convert(nameAttr), CML_convert(MMP_FragmentDefinitions));
			std::map<std::string, EFrag>::const_iterator efrag;
			for (efrag = efrags.begin(); efrag != efrags.end(); ++efrag) {
				XMLElement *FN = Ele->addChildElement(kFragmentDefXML, efrag->second.GetText().c_str());
				FN->addAttribute(CML_convert(nameAttr), efrag->first.c_str());
			}
		}

		//InputOptions
		if (InputOptions) {
			XMLElement * Ele = MetaDataListXML->addChildElement(CML_convert(MetaDataElement));
			Ele->addAttribute(CML_convert(nameAttr), CML_convert(MMP_InputOptions));
			InputOptions->WriteXML(Ele, this);
		}
		if (Annotations.size() > 0) {
			XMLElement * Ele = MetaDataListXML->addChildElement(CML_convert(MetaDataElement));
			Ele->addAttribute(CML_convert(nameAttr), CML_convert(MMP_Annotations));
			for (const std::unique_ptr<Annotation> & annotation : Annotations)
				annotation->WriteXML(Ele);
		}
		//Prefs
		if (Prefs) {
			XMLElement * Ele = MetaDataListXML->addChildElement(CML_convert(MetaDataElement));
			Ele->addAttribute(CML_convert(nameAttr), CML_convert(MMP_Preferences));
			Prefs->WriteMMPPrefs(Ele);
		}
		//Window information, open windows and default window rects
		if (wData) {
			XMLElement * Ele = MetaDataListXML->addChildElement(CML_convert(MetaDataElement));
			Ele->addAttribute(CML_convert(nameAttr), CML_convert(MMP_WindowData));
			wData->WriteXML(Ele);
		}
	}
	if (allFrames) {
		for (long iframe = 0; iframe < GetNumFrames(); iframe++) {
			GetFrame(iframe)->WriteCMLFrame(xmlRoot, AllData);
		}
	} else {
		cFrame->WriteCMLFrame(xmlRoot, AllData);
	}
	std::ostringstream CMLtext;
	CMLtext << xDoc;
	Buffer->Write(CMLtext.str().c_str(), CMLtext.str().length()); 
	return CMLtext.str().length();
}

void WindowData::WriteXML(XMLElement * parent) const {
	XMLElement * t = parent->addChildElement(CML_convert(MMP_WinDataMolWin));
	t->addRectAttribute(MolWinRect);
	if (BondsVis || (BondsWinRect.x >= 0)) {
		t = parent->addChildElement(CML_convert(MMP_WinDataBondsWin));
		t->addRectAttribute(BondsWinRect);
		t->addBoolAttribute(kVisibleXML, BondsVis);
	}
	if (CoordsVis || (CoordsWinRect.x >= 0)) {
		t = parent->addChildElement(CML_convert(MMP_WinDataCoordsWin));
		t->addRectAttribute(CoordsWinRect);
		t->addBoolAttribute(kVisibleXML, CoordsVis);
	}
	if (EnergyVis || (EnergyWinRect.x >= 0)) {
		t = parent->addChildElement(CML_convert(MMP_WinDataEnergyWin));
		t->addRectAttribute(EnergyWinRect);
		t->addBoolAttribute(kVisibleXML, EnergyVis);
	}
	if (FreqVis || (FreqWinRect.x >= 0)) {
		t = parent->addChildElement(CML_convert(MMP_WinDataFreqWin));
		t->addRectAttribute(FreqWinRect);
		t->addBoolAttribute(kVisibleXML, FreqVis);
	}
	if (SurfacesVis || (SurfacesWinRect.x >= 0)) {
		t = parent->addChildElement(CML_convert(MMP_WinDataSurfacesWin));
		t->addRectAttribute(SurfacesWinRect);
		t->addBoolAttribute(kVisibleXML, SurfacesVis);
	}
	if (InputBVis || (InputBuilderRect.x >= 0)) {
		t = parent->addChildElement(CML_convert(MMP_WinDataInputBWin));
		t->addRectAttribute(InputBuilderRect);
		t->addBoolAttribute(kVisibleXML, InputBVis);
	}
	if (PrefVis || (PreferenceWinRect.x >= 0)) {
		t = parent->addChildElement(CML_convert(MMP_WinDataPrefWin));
		t->addRectAttribute(PreferenceWinRect);
		t->addBoolAttribute(kVisibleXML, PrefVis);
	}
	if (ZMatVis || (ZMatRect.x >= 0)) {
		t = parent->addChildElement(CML_convert(MMP_WinDataZMatWin));
		t->addRectAttribute(ZMatRect);
		t->addBoolAttribute(kVisibleXML, ZMatVis);
	}
}

void BasisSet::WriteXML(XMLElement * parent) const {
	XMLElement * t = parent->addChildElement(CML_convert(MMP_BasisSetElement));
	t->addAttribute(CML_convert(MMP_BSMapLength), MapLength);
	t->addAttribute(CML_convert(MMP_BSNumShells), NumShells);
	t->addAttribute(CML_convert(MMP_BSNumFunctions), NumFuncs);
	for (unsigned int i=0; i<Shells.size(); i++) {
		Shells[i].WriteXML(t);
	}
	if (BasisMap.size()) {
		std::ostringstream buf;
		for (unsigned int i=0; i<BasisMap.size(); i++) buf << BasisMap[i] << " ";
		XMLElement * map = t->addChildElement(CML_convert(ArrayElement),
														buf.str().c_str());
		map->addAttribute(CML_convert(dataTypeAttr), "xsd:decimal"); //required for the matrix XML element
		map->addAttribute(CML_convert(titleAttr), CML_convert(MMP_BSMap));
		map->addAttribute(CML_convert(sizeAttr), BasisMap.size());
	}
	if (NuclearCharge.size() && goodCharges) {
		std::ostringstream buf;
		for (unsigned int i=0; i<NuclearCharge.size(); i++) buf << NuclearCharge[i] << " ";
		XMLElement * map = t->addChildElement(CML_convert(ArrayElement),
											  buf.str().c_str());
		map->addAttribute(CML_convert(dataTypeAttr), "xsd:decimal"); //required for the matrix XML element
		map->addAttribute(CML_convert(titleAttr), CML_convert(MMP_BSNucCharge));
		map->addAttribute(CML_convert(sizeAttr), NuclearCharge.size());
	}
}
void BasisShell::WriteXML(XMLElement * parent) const {
	XMLElement * t = parent->addChildElement(CML_convert(MMP_BasisShell));
	t->addAttribute(CML_convert(MMP_BSShellType), ShellType);
	t->addAttribute(CML_convert(MMP_BSNumPrims), NumPrims);
	if (Exponent.size()) {
		std::ostringstream buf;
		for (unsigned int i=0; i<Exponent.size(); i++) buf << Exponent[i] << " ";
		XMLElement * map = t->addChildElement(CML_convert(ArrayElement),
											  buf.str().c_str());
		map->addAttribute(CML_convert(dataTypeAttr), "xsd:decimal"); //required for the matrix XML element
		map->addAttribute(CML_convert(titleAttr), CML_convert(MMP_BSExponent));
		map->addAttribute(CML_convert(sizeAttr), Exponent.size());
	}
	if (NormCoef.size()) {
		std::ostringstream buf;
		for (unsigned int i=0; i<NormCoef.size(); i++) buf << NormCoef[i] << " ";
		XMLElement * map = t->addChildElement(CML_convert(ArrayElement),
											  buf.str().c_str());
		map->addAttribute(CML_convert(dataTypeAttr), "xsd:decimal"); //required for the matrix XML element
		map->addAttribute(CML_convert(titleAttr), CML_convert(MMP_BSNormCoef));
		map->addAttribute(CML_convert(sizeAttr), NormCoef.size());
	}
	if (InputCoef.size()) {
		std::ostringstream buf;
		for (unsigned int i=0; i<InputCoef.size(); i++) buf << InputCoef[i] << " ";
		XMLElement * map = t->addChildElement(CML_convert(ArrayElement),
											  buf.str().c_str());
		map->addAttribute(CML_convert(dataTypeAttr), "xsd:decimal"); //required for the matrix XML element
		map->addAttribute(CML_convert(titleAttr), CML_convert(MMP_BSInputCoef));
		map->addAttribute(CML_convert(sizeAttr), InputCoef.size());
	}
}

namespace {

/// Numbers separated by spaces, with the digits that read back as the same doubles.
std::string SpectrumNumbers(std::initializer_list<double> values) {
	std::ostringstream buf;
	buf << std::setprecision(std::numeric_limits<double>::max_digits10);
	const char * separator = "";
	for (double value : values) {
		buf << separator << value;
		separator = " ";
	}
	return buf.str();
}

/// The per-atom elements are in the order of the atom array.
void WriteSpectraXML(XMLElement * parent, const mmp::SpectrumData & spectra) {
	XMLElement * element = parent->addChildElement(CML_convert(MMP_Spectra));
	for (const mmp::ElectronicState & state : spectra.states) {
		XMLElement * excitation = element->addChildElement(
			"excitation", SpectrumNumbers({state.energyEv, state.oscillatorStrength}).c_str());
		excitation->addAttribute("number", state.number);
		if (!state.spin.empty()) excitation->addAttribute("spin", state.spin.c_str());
	}
	for (const mmp::NmrShielding & shielding : spectra.shieldings)
		element->addChildElement(
			"shielding", SpectrumNumbers({shielding.isotropic, shielding.anisotropy}).c_str());
	for (const std::string & isotope : spectra.isotopes)
		element->addChildElement("isotope", isotope.c_str());
	if (!spectra.couplings.empty()) {
		std::ostringstream buf;
		buf << std::setprecision(std::numeric_limits<double>::max_digits10);
		for (size_t i = 0; i < spectra.couplings.size(); i++)
			buf << (i ? " " : "") << spectra.couplings[i];
		element->addChildElement("couplings", buf.str().c_str());
	}
}

/// The atom indices are in the order of the atom array.
void WriteFragmentsXML(XMLElement * parent, const mmp::Fragmentation & fragmentation) {
	XMLElement * element = parent->addChildElement(CML_convert(MMP_Fragments));
	if (fragmentation.hydrogenCaps) element->addAttribute("caps", "hydrogen");
	for (const mmp::Fragment & fragment : fragmentation.fragments) {
		std::ostringstream atoms;
		for (std::size_t i = 0; i < fragment.atoms.size(); i++)
			atoms << (i ? " " : "") << fragment.atoms[i];
		XMLElement * child = element->addChildElement("fragment", atoms.str().c_str());
		child->addAttribute("charge", fragment.charge);
		child->addAttribute("multiplicity", fragment.multiplicity);
	}
	if (!fragmentation.listedBonds.empty()) {
		std::ostringstream bonds;
		const char * separator = "";
		for (const mmp::AtomPair & bond : fragmentation.listedBonds) {
			bonds << separator << bond.first << " " << bond.second;
			separator = " ";
		}
		element->addChildElement("listedBonds", bonds.str().c_str());
	}
}

/// A missing coordination number is read back as the element's default, so a zero (from bond orders
/// or the user) must be written unless the default is zero too.
bool StoresCoordination(const mpAtom & atom) {
	return atom.GetCoordinationNumber() || atom.DefaultCoordinationNumber();
}

} // namespace

long Frame::WriteCMLFrame(XMLElement * parent, bool AllData) {
	XMLElement * molElement = parent->addChildElement(CML_convert(MoleculeElement));
	XMLElement * AArrayElement = molElement->addChildElement(CML_convert(AtomArrayElement));
	char line[kMaxLineLength];
	bool	AtomAttributes=false;
	for (int i=0; i<GetNumAtoms(); i++) {
			//output CML2 style atom information of the form:
			//   <atom id="a1" elementType="C" x3="-0.0167" y3="1.3781" z3="0.0096"/>
		XMLElement * atomEle = AArrayElement->addChildElement(CML_convert(AtomElement));
			//id's are used to reference the atoms later for bonding, I will generate
			//simple ids 'a' + index number (the CML spec discourages the use of all numeric ids)
		snprintf(line, kMaxLineLength, "a%d", i);
		atomEle->addAttribute(CML_convert(IdAttr), line);
		atomEle->addAttribute(CML_convert(elementTypeAttr), CML_TypetoName(Atoms[i].GetType()));
		snprintf(line, kMaxLineLength, "%f", Atoms[i].Position.x);
		atomEle->addAttribute(CML_convert(X3Attr), line);
		snprintf(line, kMaxLineLength, "%f", Atoms[i].Position.y);
		atomEle->addAttribute(CML_convert(Y3Attr), line);
		snprintf(line, kMaxLineLength, "%f", Atoms[i].Position.z);
		atomEle->addAttribute(CML_convert(Z3Attr), line);
		if (Atoms[i].GetSelectState() || Atoms[i].IsSIMOMMAtom() ||
			Atoms[i].IsEffectiveFragment() || Atoms[i].GetInvisibility() ||
			Atoms[i].IsSymmetryUnique() || StoresCoordination(Atoms[i]) ||
			Atoms[i].GetLonePairCount())
			AtomAttributes = true;
	}
	bool	NonCMLBonds = false;
	//Add the bonds next
	if (GetNumBonds() > 0) {
		XMLElement * bondArrayEle = molElement->addChildElement(CML_convert(BondArrayElement));
		for (int j=0; j<GetNumBonds(); j++) {
				// <bond id="b1" atomRefs2="a1 a2" order="S"/>
				//CML only specifies single, double, triple, and aromatic bonds
				//Need to handle hydrogen bonds as an extension
				if ((Bonds[j].Order == BondOrder::kHydrogenBond) ||
					(Bonds[j].Order > BondOrder::kAromaticBond)) {
					NonCMLBonds = true;
					continue;
				}
			XMLElement * bondEle = bondArrayEle->addChildElement(CML_convert(BondElement));
			snprintf(line, kMaxLineLength, "b%d", j);
			bondEle->addAttribute(CML_convert(IdAttr), line);
			snprintf(line, kMaxLineLength, "a%ld a%ld", Bonds[j].Atom1, Bonds[j].Atom2);
			bondEle->addAttribute(CML_convert(atomRefs2Attr), line);
			bondEle->addAttribute(CML_convert(orderAttr), CML_convert(Bonds[j].Order));
		}
	}
	if (AllData) { //Add in the extra stuff that CML doesn't appear to support yet
					//These are non-standard XML extensions to CML
		XMLElement * listElement = NULL;
		if ((Orbs.size() > 0) || (Energy != 0.0) || (Energies.size() > 0) || (time != 0.0) ||
			(IRCPt != 0) || Gradient || Vibs || !Surfaces.empty() || NonCMLBonds ||
			AtomAttributes || !Spectra.Empty() || !Fragments.Empty()) {
			listElement = molElement->addChildElement(CML_convert(ListElement));
		}
		if (AtomAttributes) {
			//Store non-standard attributes of atoms such as selection, effective fragment id, SIMOMM type
			XMLElement * AtomArrayElement = listElement->addChildElement(CML_convert(MMP_AtomAttrArrayElement));
			for (int i=0; i<GetNumAtoms(); i++) {
				if (Atoms[i].GetSelectState() || Atoms[i].IsSIMOMMAtom() ||
					Atoms[i].IsEffectiveFragment() || Atoms[i].GetInvisibility() ||
					Atoms[i].IsSymmetryUnique() || StoresCoordination(Atoms[i]) ||
					Atoms[i].GetLonePairCount()) {
					XMLElement * atomEle = AtomArrayElement->addChildElement(CML_convert(AtomElement));
					snprintf(line, kMaxLineLength, "a%d", i);
					atomEle->addAttribute(CML_convert(IdAttr), line);
					if (Atoms[i].GetSelectState())
						atomEle->addAttribute(CML_convert(selectedAttr), "true");
					if (Atoms[i].IsSIMOMMAtom())
						atomEle->addAttribute(CML_convert(SIMOMMFlagAttr), "true");
					if (Atoms[i].GetInvisibility())
						atomEle->addAttribute(CML_convert(invisibleAttr), "true");
					if (Atoms[i].IsSymmetryUnique())
						atomEle->addAttribute(CML_convert(symmetryUniqueAttr), "true");
					if (Atoms[i].IsEffectiveFragment()) {
						snprintf(line, kMaxLineLength, "%ld", Atoms[i].GetFragmentNumber());
						atomEle->addAttribute(CML_convert(effectiveFragmentIdAttr), line);
					}
					if (StoresCoordination(Atoms[i])) {
						snprintf(line, kMaxLineLength, "%d", Atoms[i].GetCoordinationNumber());
						atomEle->addAttribute(CML_convert(coordinationNumberAttr), line);
					}
					if (Atoms[i].GetLonePairCount()) {
						snprintf(line, kMaxLineLength, "%d", Atoms[i].GetLonePairCount());
						atomEle->addAttribute(CML_convert(lonePairCountAttr), line);
					}
				}
			}
			
		}
		if (NonCMLBonds) {
			XMLElement * bondArrayEle = listElement->addChildElement(CML_convert(MMP_BondArrayElement));
			for (int j=0; j<GetNumBonds(); j++) {
				// <bond id="b1" atomRefs2="a1 a2" order="S"/>
				//CML only specifies single, double, triple, and aromatic bonds
				//Need to handle hydrogen bonds as an extension
				if ((Bonds[j].Order >= BondOrder::kSingleBond) &&
					(Bonds[j].Order <= BondOrder::kTripleBond)) {
					continue;
				}
				XMLElement * bondEle = bondArrayEle->addChildElement(CML_convert(BondElement));
				snprintf(line, kMaxLineLength, "b%d", j);
				bondEle->addAttribute(CML_convert(IdAttr), line);
				snprintf(line, kMaxLineLength, "a%ld a%ld", Bonds[j].Atom1, Bonds[j].Atom2);
				bondEle->addAttribute(CML_convert(atomRefs2Attr), line);
				bondEle->addAttribute(CML_convert(orderAttr), CML_convert(Bonds[j].Order));
			}
		}
		//items: gradient, SpecialAtoms, KE, Energy, MP2Energy, IRCPt, time, Vibs,
		//       MOVectors, Surfaces
		if (Energy != 0.0) {
			std::ostringstream rbuf;
			rbuf.setf(std::ios::scientific, std::ios::floatfield);
			rbuf.precision(9);
			rbuf <<Energy;
			XMLElement * Ele = listElement->addChildElement(CML_convert(ScalarElement),
														  rbuf.str().c_str());
			Ele->addAttribute(CML_convert(titleAttr), CML_convert(MMP_Energy));
		}
		std::vector<EnergyValue>::const_iterator it = Energies.begin();
		while (it != Energies.end()) {
			std::ostringstream rbuf;
			rbuf.clear();
			rbuf.setf(std::ios::scientific, std::ios::floatfield);
			rbuf.precision(9);
			rbuf << (*it).value;
			XMLElement * Ele = listElement->addChildElement(CML_convert(ScalarElement),
															rbuf.str().c_str());
			MMP_NameSpace tp;
			switch ((*it).type) {
				case TypeOfEnergy::PT2Energy:
					tp = MMP_MP2Energy;
					break;
				case TypeOfEnergy::KineticEnergy:
					tp = MMP_KineticEnergy;
					break;
				case TypeOfEnergy::RHFEnergy:
					tp = MMP_RHFEnergy;
					break;
				case TypeOfEnergy::UHFEnergy:
					tp = MMP_UHFEnergy;
					break;
				case TypeOfEnergy::DFTEnergy:
					tp = MMP_DFTEnergy;
					break;
				case TypeOfEnergy::CCSDEnergy:
					tp = MMP_CCSDEnergy;
					break;
				case TypeOfEnergy::CCSDPTPEnergy:
					tp = MMP_CCSDTEnergy;
					break;
				case TypeOfEnergy::ROHFEnergy:
					tp = MMP_ROHFEnergy;
					break;
				case TypeOfEnergy::GVBEnergy:
					tp = MMP_GVBEnergy;
					break;
				case TypeOfEnergy::MCSCFEnergy:
					tp = MMP_MCSCFEnergy;
					break;
				case TypeOfEnergy::CIEnergy:
					tp = MMP_CIEnergy;
					break;
				default:
					tp = MMP_Energy;
			}
			Ele->addAttribute(CML_convert(titleAttr), CML_convert(tp));
			++it;
		}
		if (time != 0.0) {
			std::ostringstream rbuf;
			rbuf << time;
			XMLElement * Ele = listElement->addChildElement(CML_convert(ScalarElement),
														   rbuf.str().c_str());
			Ele->addAttribute(CML_convert(titleAttr), CML_convert(MMP_Time));
		}
		if (IRCPt != 0) {
			std::ostringstream rbuf;
			rbuf << IRCPt;
			XMLElement * Ele = listElement->addChildElement(CML_convert(ScalarElement),
														   rbuf.str().c_str());
			Ele->addAttribute(CML_convert(titleAttr), CML_convert(MMP_ReactionCoord));
		}
		if (!SpecialAtoms.empty()) {
/*			std::ostringstream atmbuf;
			char line[kMaxLineLength];
			for (int i=0; i<(NumModes*GetNumAtoms()); i++) {
				if (i>0) atmbuf << " ";
				atmbuf << NormMode[i].x << " " 
					<< NormMode[i].y << " "
					<< NormMode[i].z;
			}
			XMLElement * modes = parent->addChildElement(CML_convert(MatrixElement),
														 atmbuf.str().c_str());
			modes->addAttribute(CML_convert(dataTypeAttr), "xsd:decimal");//required for the matrix XML element
			modes->addAttribute(CML_convert(titleAttr), "Vibrational Frequencies");
			modes->addAttribute(CML_convert(columnsAttr), "3");
			snprintf(line, kMaxLineLength, "%d", (NumModes*GetNumAtoms()));
			modes->addAttribute(CML_convert(rowsAttr), line);
			*/
		}
		if (Gradient) Gradient->WriteXML(listElement);
		if (Vibs) Vibs->WriteXML(listElement, GetNumAtoms());
		if (!Spectra.Empty()) WriteSpectraXML(listElement, Spectra);
		if (!Fragments.Empty()) WriteFragmentsXML(listElement, Fragments);
		//MOVectors  put this in a list element
		if (Orbs.size() > 0) {
			for (const auto & OrbSet : Orbs) OrbSet->WriteXML(listElement);
		}
		//Surfaces
		for (const std::unique_ptr<Surface> & surf : Surfaces) surf->WriteXML(listElement);
	}
	return 1;
}

void OrbitalRec::WriteXML(XMLElement * parent) const {
	char line[kMaxLineLength];
	XMLElement * orbElem = parent->addChildElement(CML_convert(MMP_OrbitalSet));
	orbElem->addAttribute(CML_convert(MMP_OrbitalTypeAttr), ConvertTypeOfOrbital(OrbitalType));
	orbElem->addAttribute(CML_convert(MMP_WavefunctionType), ConvertTypeOfWavefunction(BaseWavefunction));
	if (!Label.empty()) orbElem->addChildElement(CML_convert(MMP_OrbitalLabel), Label.c_str());
	if (NumAlphaOrbs) {
		std::ostringstream rbuf;
		rbuf << NumAlphaOrbs;
		orbElem->addAttribute(CML_convert(MMP_NumAlphaOrbs), rbuf.str().c_str());
	}
	if (NumBetaOrbs) {
		std::ostringstream bbuf;
		bbuf << NumBetaOrbs;
		orbElem->addAttribute(CML_convert(MMP_NumBetaOrbs), bbuf.str().c_str());
	}
	if (NumOccupiedAlphaOrbs) {
		std::ostringstream rbuf;
		rbuf << NumOccupiedAlphaOrbs;
		orbElem->addAttribute(CML_convert(MMP_NumOccAlphaOrbs), rbuf.str().c_str());
	}
	if (NumOccupiedBetaOrbs) {
		std::ostringstream bbuf;
		bbuf << NumOccupiedBetaOrbs;
		orbElem->addAttribute(CML_convert(MMP_NumOccBetaOrbs), bbuf.str().c_str());
	}
	if (NumBasisFunctions) {
		std::ostringstream bbuf;
		bbuf << NumBasisFunctions;
		orbElem->addAttribute(CML_convert(MMP_NumBasisFunctions), bbuf.str().c_str());
	}
	if (StartingOffset>0) {
		std::ostringstream bbuf;
		bbuf << StartingOffset;
		orbElem->addAttribute(CML_convert(MMP_StartingOrbOffset), bbuf.str().c_str());
	}
	if (!Vectors.empty()) {
		std::ostringstream fbuf;
		for (int i=0; i<NumAlphaOrbs; i++) {
			for (int j=0; j<NumBasisFunctions; j++) {
				fbuf << Vectors[(i*NumBasisFunctions)+j] << " ";
			}
		}
		XMLElement * vectors = orbElem->addChildElement(CML_convert(MatrixElement),
													 fbuf.str().c_str());
		vectors->addAttribute(CML_convert(dataTypeAttr), "xsd:decimal"); //required for the matrix XML element
		vectors->addAttribute(CML_convert(titleAttr), CML_convert(MMP_OrbVectors));
		snprintf(line, kMaxLineLength, "%ld", NumAlphaOrbs);
		vectors->addAttribute(CML_convert(columnsAttr), line);
		snprintf(line, kMaxLineLength, "%ld", NumBasisFunctions);
		vectors->addAttribute(CML_convert(rowsAttr), line);
	}
	if (!VectorsB.empty()) {
		std::ostringstream fbuf;
		for (int i=0; i<NumBetaOrbs; i++) {
			for (int j=0; j<NumBasisFunctions; j++) {
				fbuf << VectorsB[(i*NumBasisFunctions)+j] << " ";
			}
		}
		XMLElement * vectors = orbElem->addChildElement(CML_convert(MatrixElement),
														fbuf.str().c_str());
		vectors->addAttribute(CML_convert(dataTypeAttr), "xsd:decimal"); //required for the matrix XML element
		vectors->addAttribute(CML_convert(titleAttr), CML_convert(MMP_BetaOrbVectors));
		snprintf(line, kMaxLineLength, "%ld", NumBetaOrbs);
		vectors->addAttribute(CML_convert(columnsAttr), line);
		snprintf(line, kMaxLineLength, "%ld", NumBasisFunctions);
		vectors->addAttribute(CML_convert(rowsAttr), line);
	}
	if (!Energy.empty()) {
		std::ostringstream fbuf;
		for (int i=0; i<NumAlphaOrbs; i++) {
			fbuf << Energy[i] << " ";
		}
		XMLElement * vectors = orbElem->addChildElement(CML_convert(ArrayElement),
														fbuf.str().c_str());
		vectors->addAttribute(CML_convert(dataTypeAttr), "xsd:decimal"); //required for the matrix XML element
		vectors->addAttribute(CML_convert(titleAttr), CML_convert(MMP_OrbEnergies));
		snprintf(line, kMaxLineLength, "%ld", NumAlphaOrbs);
		vectors->addAttribute(CML_convert(sizeAttr), line);
	}
	if (!EnergyB.empty()) {
		std::ostringstream fbuf;
		for (int i=0; i<NumBetaOrbs; i++) {
			fbuf << EnergyB[i] << " ";
		}
		XMLElement * vectors = orbElem->addChildElement(CML_convert(ArrayElement),
														fbuf.str().c_str());
		vectors->addAttribute(CML_convert(dataTypeAttr), "xsd:decimal"); //required for the matrix XML element
		vectors->addAttribute(CML_convert(titleAttr), CML_convert(MMP_BetaOrbEnergies));
		snprintf(line, kMaxLineLength, "%ld", NumBetaOrbs);
		vectors->addAttribute(CML_convert(sizeAttr), line);
	}
	if (!OrbOccupation.empty()) {
		std::ostringstream fbuf;
		for (int i=0; i<NumAlphaOrbs; i++) {
			fbuf << OrbOccupation[i] << " ";
		}
		XMLElement * vectors = orbElem->addChildElement(CML_convert(ArrayElement),
														fbuf.str().c_str());
		vectors->addAttribute(CML_convert(dataTypeAttr), "xsd:decimal"); //required for the matrix XML element
		vectors->addAttribute(CML_convert(titleAttr), CML_convert(MMP_OrbOccupations));
		snprintf(line, kMaxLineLength, "%ld", NumAlphaOrbs);
		vectors->addAttribute(CML_convert(sizeAttr), line);
	}
	if (!OrbOccupationB.empty()) {
		std::ostringstream fbuf;
		for (int i=0; i<NumBetaOrbs; i++) {
			fbuf << OrbOccupationB[i] << " " ;
		}
		XMLElement * vectors = orbElem->addChildElement(CML_convert(ArrayElement),
														fbuf.str().c_str());
		vectors->addAttribute(CML_convert(dataTypeAttr), "xsd:decimal"); //required for the matrix XML element
		vectors->addAttribute(CML_convert(titleAttr), CML_convert(MMP_BetaOrbOccupations));
		snprintf(line, kMaxLineLength, "%ld", NumBetaOrbs);
		vectors->addAttribute(CML_convert(sizeAttr), line);
	}
	if (!SymType.empty()) {
		std::ostringstream sbuf;
		for (int i=0; i<NumAlphaOrbs; i++) {
			sbuf << SymType[i] << " ";
		}
		XMLElement * vectors = orbElem->addChildElement(CML_convert(ArrayElement), sbuf.str().c_str());
		vectors->addAttribute(CML_convert(dataTypeAttr), "xsd:string"); //required for the matrix XML element
		vectors->addAttribute(CML_convert(titleAttr), CML_convert(MMP_OrbSyms));
		snprintf(line, kMaxLineLength, "%ld", NumAlphaOrbs);
		vectors->addAttribute(CML_convert(sizeAttr), line);
	}
	if (!SymTypeB.empty()) {
		std::ostringstream sbuf;
		for (int i=0; i<NumBetaOrbs; i++) {
			sbuf << SymTypeB[i] << " ";
		}
		XMLElement * vectors = orbElem->addChildElement(CML_convert(ArrayElement), sbuf.str().c_str());
		vectors->addAttribute(CML_convert(dataTypeAttr), "xsd:string"); //required for the matrix XML element
		vectors->addAttribute(CML_convert(titleAttr), CML_convert(MMP_BetaOrbSyms));
		snprintf(line, kMaxLineLength, "%ld", NumBetaOrbs);
		vectors->addAttribute(CML_convert(sizeAttr), line);
	}
}

void VibRec::WriteXML(XMLElement * parent, long NumAtoms) const {
	//The modes are indexed by their count. A record that holds fewer is refused by
	//ReadXML, and with it the frame, so leave it out of the file.
	const auto complete = [this](const auto & values) {
		return static_cast<long>(values.size()) >= NumModes;
	};
	if (NumModes < 0 || !complete(Frequencies) ||
		static_cast<long>(NormMode.size()) < NumModes * NumAtoms) {
		MMP_LOG_WARNING("The normal modes are incomplete and are not written.");
		return;
	}
	//ok the main vibrational information can clearly be stored in matrices
	//Not sure where to put the labels or the CurrentMode
	XMLElement * vibElem = parent->addChildElement(CML_convert(MMP_NormalModes));
	vibElem->addAttribute(CML_convert(MMP_NormalModesCount), NumModes);
	std::ostringstream rbuf;
	rbuf << CurrentMode;
	XMLElement * Ele = vibElem->addChildElement(CML_convert(ScalarElement),
												  rbuf.str().c_str());
	Ele->addAttribute(CML_convert(titleAttr), CML_convert(MMP_CurrentMode));
	//Build a space separated string of the vibrational frequencies
	std::ostringstream fbuf;
	for (unsigned int i=0; i<Frequencies.size(); i++) {
		if (i>0) fbuf << "|";
		fbuf << Frequencies[i];
	}
	XMLElement * freqXML = vibElem->addChildElement(CML_convert(ArrayElement),
												 fbuf.str().c_str());
	char line[kMaxLineLength];
	freqXML->addAttribute(CML_convert(dataTypeAttr), "xsd:string");
	freqXML->addAttribute(CML_convert(titleAttr), CML_convert(MMP_VibFrequencies));
	snprintf(line, kMaxLineLength, "%ld", NumModes);
	freqXML->addAttribute(CML_convert(sizeAttr), line);
		//Add Normal Modes as a matrix
	std::ostringstream freqbuf;
	for (int i=0; i<(NumModes*NumAtoms); i++) {
		if (i>0) freqbuf << " ";
		freqbuf << NormMode[i].x << " " 
			<< NormMode[i].y << " "
			<< NormMode[i].z;
	}
	XMLElement * modes = vibElem->addChildElement(CML_convert(MatrixElement),
												freqbuf.str().c_str());
	modes->addAttribute(CML_convert(dataTypeAttr), "xsd:decimal");//required for the matrix XML element
	modes->addAttribute(CML_convert(titleAttr), CML_convert(MMP_VibNormalModes));
	modes->addAttribute(CML_convert(columnsAttr), "3");
	snprintf(line, kMaxLineLength, "%ld", (NumModes*NumAtoms));
	modes->addAttribute(CML_convert(rowsAttr), line);

	if (!Symmetry.empty() && complete(Symmetry)) {
		std::ostringstream symmetryBuf;
		char countline[kMaxLineLength];
		for (int i=0; i<NumModes; i++) {
			if (i>0) symmetryBuf << " ";
			symmetryBuf << Symmetry[i];
		}
		XMLElement * symarray = vibElem->addChildElement(CML_convert(ArrayElement),
													  symmetryBuf.str().c_str());
		symarray->addAttribute(CML_convert(dataTypeAttr), "xsd:decimal");//required for the matrix XML element
		symarray->addAttribute(CML_convert(titleAttr), CML_convert(MMP_Symmetry));
		snprintf(countline, kMaxLineLength, "%ld", NumModes);
		symarray->addAttribute(CML_convert(sizeAttr), countline);
	}
	if (!Intensities.empty() && complete(Intensities)) {
		std::ostringstream intensitybuf;
		char countline[kMaxLineLength];
		for (int i=0; i<NumModes; i++) {
			if (i>0) intensitybuf << " ";
			intensitybuf << Intensities[i];
		}
		XMLElement * intensityArray = vibElem->addChildElement(CML_convert(ArrayElement),
													 intensitybuf.str().c_str());
		intensityArray->addAttribute(CML_convert(dataTypeAttr), "xsd:decimal");//required for the matrix XML element
		intensityArray->addAttribute(CML_convert(titleAttr), CML_convert(MMP_VibIntensity));
		snprintf(countline, kMaxLineLength, "%ld", NumModes);
		intensityArray->addAttribute(CML_convert(sizeAttr), countline);
	}
	if (!ReducedMass.empty() && complete(ReducedMass)) {
		std::ostringstream reducedMassbuf;
		char countline[kMaxLineLength];
		for (int i=0; i<NumModes; i++) {
			if (i>0) reducedMassbuf << " ";
			reducedMassbuf << ReducedMass[i];
		}
		XMLElement * massArray = vibElem->addChildElement(CML_convert(ArrayElement),
													 reducedMassbuf.str().c_str());
		massArray->addAttribute(CML_convert(dataTypeAttr), "xsd:decimal");//required for the matrix XML element
		massArray->addAttribute(CML_convert(titleAttr), CML_convert(MMP_ReducedMass));
		snprintf(countline, kMaxLineLength, "%ld", NumModes);
		massArray->addAttribute(CML_convert(sizeAttr), countline);
	}
	if (!RamanIntensity.empty() && complete(RamanIntensity)) {
		std::ostringstream ramanIntensitybuf;
		char countline[kMaxLineLength];
		for (int i=0; i<NumModes; i++) {
			if (i>0) ramanIntensitybuf << " ";
			ramanIntensitybuf << RamanIntensity[i];
		}
		XMLElement * ramanArray = vibElem->addChildElement(CML_convert(ArrayElement),
													 ramanIntensitybuf.str().c_str());
		ramanArray->addAttribute(CML_convert(dataTypeAttr), "xsd:decimal");//required for the matrix XML element
		ramanArray->addAttribute(CML_convert(titleAttr), CML_convert(MMP_RamanIntensity));
		snprintf(countline, kMaxLineLength, "%ld", NumModes);
		ramanArray->addAttribute(CML_convert(sizeAttr), countline);
	}
	if (!Depolarization.empty() && complete(Depolarization)) {
		std::ostringstream depolarizationbuf;
		char countline[kMaxLineLength];
		for (int i=0; i<NumModes; i++) {
			if (i>0) depolarizationbuf << " ";
			depolarizationbuf << Depolarization[i];
		}
		XMLElement * depolArray = vibElem->addChildElement(CML_convert(ArrayElement),
													 depolarizationbuf.str().c_str());
		depolArray->addAttribute(CML_convert(dataTypeAttr), "xsd:decimal");//required for the matrix XML element
		depolArray->addAttribute(CML_convert(titleAttr), CML_convert(MMP_Depolarization));
		snprintf(countline, kMaxLineLength, "%ld", NumModes);
		depolArray->addAttribute(CML_convert(sizeAttr), countline);
	}
}
void Internals::WriteXML(XMLElement * parent) const {
	if (MOPacStyle) {
		MOPacStyle->WriteXML(parent);
	}
}
void MOPacInternals::WriteXML(XMLElement * parent) const {
		//count, ConnectionAtoms, Values, Type
	XMLElement * t = parent->addChildElement(CML_convert(MMP_MOPacStyleInternals));
	t->addAttribute(CML_convert(MMP_MOPacStyleCount), Count);
	if (!ConnectionAtoms.empty()) {
		std::ostringstream buf;
		for (int i=0; i<Count; i++) buf << ConnectionAtoms[i] << " ";
		XMLElement * con = t->addChildElement(CML_convert(ArrayElement), buf.str().c_str());
		con->addAttribute(CML_convert(dataTypeAttr), "xsd:decimal");
		con->addAttribute(CML_convert(titleAttr), CML_convert(MMP_MOPacStyleConnections));
		con->addAttribute(CML_convert(sizeAttr), Count);
	}
	if (!Values.empty()) {
		std::ostringstream buf;
		for (int i=0; i<Count; i++) buf << Values[i] << " ";
		XMLElement * con = t->addChildElement(CML_convert(ArrayElement), buf.str().c_str());
		con->addAttribute(CML_convert(dataTypeAttr), "xsd:decimal");
		con->addAttribute(CML_convert(titleAttr), CML_convert(MMP_MOPacStyleValues));
		con->addAttribute(CML_convert(sizeAttr), Count);
	}
	if (!Type.empty()) {
		std::ostringstream buf;
		for (int i=0; i<Count; i++) buf << (int)Type[i] << " ";
		XMLElement * con = t->addChildElement(CML_convert(ArrayElement), buf.str().c_str());
		con->addAttribute(CML_convert(dataTypeAttr), "xsd:char");
		con->addAttribute(CML_convert(titleAttr), CML_convert(MMP_MOPacStyleTypes));
		con->addAttribute(CML_convert(sizeAttr), Count);
	}
}

void GradientData::WriteXML(XMLElement * parent) {
	//Gradients are floats; max_digits10 digits read back as the same float.
	const int digits = std::numeric_limits<float>::max_digits10;
	XMLElement * gradElem = parent->addChildElement(CML_convert(MMP_Gradient));
	if (HasRMS()) {	//a converged gradient has an RMS of exactly 0
		std::ostringstream rbuf;
		rbuf << std::setprecision(digits) << RMS;
		XMLElement * rmsEle = gradElem->addChildElement(CML_convert(ScalarElement),
														  rbuf.str().c_str());
		rmsEle->addAttribute(CML_convert(titleAttr), CML_convert(MMP_RMSGradient));
	}
	if (HasMaximum()) {
		std::ostringstream rbuf;
		rbuf << std::setprecision(digits) << Maximum;
		XMLElement * maxEle = gradElem->addChildElement(CML_convert(ScalarElement),
														  rbuf.str().c_str());
		maxEle->addAttribute(CML_convert(titleAttr), CML_convert(MMP_MaxGradient));
	}
	if (!CartesianGradient.empty()) {
		//Add as a matrix
		std::ostringstream gradbuf;
		gradbuf << std::setprecision(digits);
		char line[kMaxLineLength];
		for (size_t i=0; i<CartesianGradient.size(); i++) {
			if (i>0) gradbuf << " ";
			gradbuf << CartesianGradient[i].x << " " 
				<< CartesianGradient[i].y << " "
				<< CartesianGradient[i].z;
		}
		XMLElement * grad = gradElem->addChildElement(CML_convert(MatrixElement),
														gradbuf.str().c_str());
		grad->addAttribute(CML_convert(dataTypeAttr), "xsd:decimal");//required for the matrix XML element
		grad->addAttribute(CML_convert(titleAttr), CML_convert(MMP_CartesianGradient));
		grad->addAttribute(CML_convert(columnsAttr), "3");
		snprintf(line, kMaxLineLength, "%zu", CartesianGradient.size());
		grad->addAttribute(CML_convert(rowsAttr), line);
	}
}


void AnnotationMarker::WriteXML(XMLElement * parent) const {
	XMLElement * Elem = parent->addChildElement(kAnnotationXML);
	Elem->addAttribute(CML_convert(titleAttr), CML_convert(MMP_AnnotationMarker));
	Elem->addAttribute(kAnnAtom1XML, atoms[0]);
}

void AnnotationLength::WriteXML(XMLElement * parent) const {
	XMLElement * Elem = parent->addChildElement(kAnnotationXML);
	Elem->addAttribute(CML_convert(titleAttr), CML_convert(MMP_AnnotationLength));
	Elem->addAttribute(kAnnAtom1XML, atoms[0]);
	Elem->addAttribute(kAnnAtom2XML, atoms[1]);
}

void AnnotationAngle::WriteXML(XMLElement * parent) const {
	XMLElement * Elem = parent->addChildElement(kAnnotationXML);
	Elem->addAttribute(CML_convert(titleAttr), CML_convert(MMP_AnnotationAngle));
	Elem->addAttribute(kAnnAtom1XML, atoms[0]);
	Elem->addAttribute(kAnnAtom2XML, atoms[1]);
	Elem->addAttribute(kAnnAtom3XML, atoms[2]);
}

void AnnotationDihedral::WriteXML(XMLElement * parent) const {
	XMLElement * Elem = parent->addChildElement(kAnnotationXML);
	Elem->addAttribute(CML_convert(titleAttr), CML_convert(MMP_AnnotationDihedral));
	Elem->addAttribute(kAnnAtom1XML, atoms[0]);
	Elem->addAttribute(kAnnAtom2XML, atoms[1]);
	Elem->addAttribute(kAnnAtom3XML, atoms[2]);
	Elem->addAttribute(kAnnAtom4XML, atoms[3]);
}
XMLElement * XMLElement::AddLongArray(const std::vector<long> & array, const char * myname, const char * title, long count) {
	XMLElement * result=NULL;
	long num = count;
	if (num>static_cast<long>(array.size())) num = static_cast<long>(array.size());
	if (num<0) num = static_cast<long>(array.size());
	if (num<1) return result; //If the array is empty there is nothing to add!
	std::ostringstream temp;
	for (long i=0; i< num; i++) {
		if (i != 0) temp << " ";
		if (i < static_cast<long>(array.size())) {
			temp << array[i];
		}
	}
	result = addChildElement(myname, temp.str().c_str());
	result->addAttribute(CML_convert(dataTypeAttr), "xsd:integer"); //required for the array XML element
	result->addAttribute(CML_convert(titleAttr), title);
	temp.clear();
	temp << num;
	result->addAttribute(CML_convert(sizeAttr), num);
	return result;
}

