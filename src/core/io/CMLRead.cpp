/*
 *  (c) 2005 Iowa State University
 *      see the LICENSE file in the top level directory
 */
/* CML file parsing routines

	4/20/2003 - First try at CML parsing -- Troy
	1/2005	- Redone to use custom XML handling and CML 1 and 2 support -- Brett Bode
*/
/* CML file reading routines: OpenCMLFile, window and frame (split out of CML.cpp) */

#include "Globals.h"
#include "MoleculeData.h"
#include "Frame.h"
#include "BFiles.h"
#include "LineScan.h"
#include "myFiles.h"
#include "Progress.h"
#include "Prefs.h"
#include "Gradient.h"
#include "BasisSet.h"
#include "GlobalExceptions.h"
#include <iomanip>
#include <limits>

#include <string>
#include <vector>
#include <sstream>
#include <string.h>
#include <iomanip>
#include <stdio.h>

#include "XML.hpp"
#include "CML.h"
#include "Internals.h"
#include "InputData.h"
#include "Math3D.h"
#include "Log.h"
#if defined(WIN32)
#undef AddAtom
#endif

/// The annotation of type T described by element, or null when it cannot be read.
template <class T> static std::unique_ptr<Annotation> ReadAnnotation(XMLElement * element) {
	auto annotation = std::make_unique<T>();
	if (!annotation->ReadXML(element)) return nullptr;
	return annotation;
}

/* Parse a CML1 or CML2 file */
namespace {

/// The position in three coordinate attributes. Throws DataError unless each is a number.
CPoint3D ReadCoordinates(const char * x, const char * y, const char * z) {
	const auto xValue = mmp::FloatAt(x, 0), yValue = mmp::FloatAt(y, 0),
			   zValue = mmp::FloatAt(z, 0);
	if (!xValue || !yValue || !zValue)
		throw DataError(std::string("an atom's position is not three numbers: ") + x + ", " + y +
						", " + z);
	return CPoint3D(*xValue, *yValue, *zValue);
}

} // namespace

long MoleculeData::OpenCMLFile(BufferFile * Buffer, WinPrefs * Prefs, WindowData * wData,
							   Progress * ProgressInd, bool readPrefs, bool UseAutoBond) {
	short errors = 0;
	long result = 0;
	long targetFrameNum = 1;

	Frame * lFrame = cFrame;
	bool firstFrame = true;
	
	FileOffset fsize = Buffer->GetFileSize();
	auto xmlbuffer = std::make_unique<char[]>(fsize+1);
	Buffer->SetFilePos(0);
	Buffer->Read(xmlbuffer.get(), fsize);

	try {
		XMLDocument xDoc(std::move(xmlbuffer), fsize);
		if (ProgressInd) ProgressInd->ChangeText("Parsing CML...");
		if (xDoc.parse()) {
			XMLElement * root = xDoc.getDocumentRoot();
			//need to handle cases where <CML> and <Molecule> are both present
			CML_Element rootname;
			if (CML_convert(root->getName(), rootname)) {
				switch (rootname) {
					case CMLElement:
					{
						const char * title = root->getAttributeValue(CML_convert(titleAttr));
						if (title) {
							std::string label(title);	//SetDescription takes a mutable string
							SetDescription(&label[0]);
						}
						XMLElementList children = root->getChildren();
						for (int i=0; i<children.length(); i++) {
							XMLElement * child = children.item(i);
							// Stays at the invalid value, the default case below,
							// for a name that is not known.
							CML_Element elName = NumberCMLElements;
							CML_convert(child->getName(), elName);
							if (ProgressInd) {
								ProgressInd->ChangeText("Reading CML elements...");
								if (!ProgressInd->UpdateProgress((100 * i) / children.length())) {
									throw UserCancel();
								}
							}
							switch (elName) {
								case MoleculeElement:
									if (!firstFrame) {	//Add new frame
										lFrame = AddFrame(lFrame->GetNumAtoms(),0);
									}
									firstFrame = false;
									lFrame->ReadCMLMolecule(child);
									if (UseAutoBond && (result < 10))	//setup bonds, if needed
										lFrame->SetBonds(Prefs, true, ProgressInd);
									break;
								case MatrixElement:
								{	//The only Matrix element we expect here is the rotation matrix
									const char * title = child->getAttributeValue(CML_convert(titleAttr));
									if (title) {
										if (!strcmp(title, CML_convert(MMP_RotationMatrix))) {
											long cols=0, rows=0;
											child->getAttributeValue(CML_convert(columnsAttr), cols);
											child->getAttributeValue(CML_convert(rowsAttr), rows);
											if ((cols==4)&&(rows==4)) {
												//A matrix short of its 16 numbers is ignored.
												const char * val = child->getValue();
												float numbers[16];
												int count = 0;
												for (int pos = 0, nchar = 0; val && count < 16;
													 count++, pos += nchar) {
													if (sscanf(&(val[pos]), "%f%n",
															   &(numbers[count]), &nchar) != 1)
														break;
												}
												if (count == 16) {
													for (int tri=0; tri<4; tri++) {
														for (int j = 0; j < 4; j++)
															TotalRotation[j][tri] =
																numbers[4 * tri + j];
													}
													Centroid.x = TotalRotation[3][0];
													Centroid.y = TotalRotation[3][1];
													Centroid.z = TotalRotation[3][2];
													TotalRotation[3][0] = 0.0f;
													TotalRotation[3][1] = 0.0f;
													TotalRotation[3][2] = 0.0f;
													OrthogonalizeRotationMatrix(TotalRotation);
												}
											}
										}
									}
								}
									break;
								case MetaDataListElement:
								{
									if (readPrefs) {
										XMLElement * mdchild = child->getFirstChild();
										while (mdchild != NULL) {
											const char * name = mdchild->getAttributeValue(CML_convert(nameAttr));
											if (name) {
												MMP_MetadataNamespace attr;
												if (CML_convert(name, attr)) {
													switch (attr) {
														case MMP_MaxSize:
														{
															float val;
															if (mdchild->getAttributeValue(CML_convert(contentAttr), val)) {
																if (val > 0.0) MaxSize = val;
															}
														}
															break;
														case MMP_WindowSize:
														{
															float val;
															if (mdchild->getAttributeValue(CML_convert(contentAttr), val)) {
																if (val > 0.0) WindowSize = val;
															}
														}
															break;
														case MMP_CurrentFrame:
														{
															long val;
															if (mdchild->getAttributeValue(CML_convert(contentAttr), val)) {
																targetFrameNum = val;
															}
														}
															break;
														case MMP_DrawNormalMode:
														{
															bool val;
															if (mdchild->getAttributeValue(CML_convert(contentAttr), val))
																SetDrawMode(val);
														}
															break;
														case MMP_DrawSpecialAtoms:
														{
															bool val;
															if (mdchild->getAttributeValue(CML_convert(contentAttr), val))
																SetSpecialAtomDrawMode(val);
														}
															break;
														case MMP_ShowAxis:
														{
															bool val;
															if (mdchild->getAttributeValue(CML_convert(contentAttr), val))
																SetShowAxis(val);
														}
															break;
														case MMP_ShowAtomLabels:
														{
															bool val;
															if (mdchild->getAttributeValue(CML_convert(contentAttr), val))
																Prefs->ShowAtomicSymbolLabels(val);
														}
															break;
														case MMP_LabelHAtoms:
														{
															bool val;
															if (mdchild->getAttributeValue(CML_convert(contentAttr), val))
																SetHLabelMode(val);
														}
															break;
														case MMP_ShowAtomNumbers:
														{
															bool val;
															if (mdchild->getAttributeValue(CML_convert(contentAttr), val))
																Prefs->ShowAtomNumberLabels(val);
														}
															break;
														case MMP_InternalCoordinates:
														{	//There should be only one
															if (!(IntCoords)) {
																IntCoords = std::make_unique<Internals>();
																IntCoords->ReadXML(mdchild);
															}
														}
															break;
														case MMP_BasisSet:
															if (!Basis) Basis = BasisSet::ReadXML(mdchild);
															break;
														case MMP_FragmentNameList:
														{
															XMLElement * frags = mdchild->getFirstChild();
															while (frags != NULL) {
																const char * fragName = frags->getName();
																if (fragName) {
																	if (!strcmp(fragName, "FRAGNAME")) {
																		// <FRAGNAME/> has no text; keep its
																		// place, the names go by fragment number.
																		const char * text = frags->getValue();
																		FragmentNames.emplace_back(text ? text : "");
																	}
																}
																frags = frags->getNextChild();
															}
														}
															break;
														case MMP_FragmentDefinitions:
															{
																XMLElement *frags = mdchild->getFirstChild();
																const char *fragname;
																while (frags != NULL) {
																	const char *elemName = frags->getName();
																	if (elemName) {
																		if (!strcmp(elemName, "Fragment")) {
																			// Without a name or a definition
																			// there is nothing to keep.
																			fragname = frags->getAttributeValue(CML_convert(nameAttr));
																			const char * text = frags->getValue();
																			// EFrag cannot parse a
																			// definition without lines.
																			if (fragname && text &&
																				text[strspn(
																					text,
																					" \t\r\n")])
																				efrags.insert(std::pair<std::string, EFrag>(fragname, EFrag(text)));
																		}
																	}
																	frags = frags->getNextChild();
																}
															}
															break;
														case MMP_InputOptions:
														{
															InputOptions.reset(new InputData);
															InputOptions->ReadXML(mdchild, this);
														}
															break;
														case MMP_Annotations:
														{
															XMLElement * AnnChild = mdchild->getFirstChild();
															while (AnnChild) {
																if (AnnChild->isName(kAnnotationXML)) {
																	const char * childtype = AnnChild->getAttributeValue(CML_convert(titleAttr));
																	if (childtype) {
																		MMP_AnnotationTypesNS annotAttr;
																		if (CML_convert(childtype, annotAttr)) {
																			switch (annotAttr) {
																				case MMP_AnnotationMarker:
																					AddAnnotation(
																						ReadAnnotation<
																							AnnotationMarker>(
																							AnnChild));
																					break;
																				case MMP_AnnotationLength:
																					AddAnnotation(
																						ReadAnnotation<
																							AnnotationLength>(
																							AnnChild));
																					break;
																				case MMP_AnnotationAngle:
																					AddAnnotation(
																						ReadAnnotation<
																							AnnotationAngle>(
																							AnnChild));
																					break;
																				case MMP_AnnotationDihedral:
																					AddAnnotation(
																						ReadAnnotation<
																							AnnotationDihedral>(
																							AnnChild));
																					break;
																				default:
																				{
																					LogMessage("Unknown CML element in OpenCMLFile: %s", child->getName());
																				}
																			}
																		}
																	}
																}
																AnnChild = AnnChild->getNextChild();
															}
														}
															break;
														case MMP_Preferences:
															if (readPrefs) {
																Prefs->ReadMMPPrefs(mdchild);
																result = 10;
															}
															break;
														case MMP_WindowData:
															if (wData) wData->ReadXML(mdchild);
															break;
														default:
														{
															LogMessage("Unknown CML element in OpenCMLFile: %s", child->getName());
														}
													}
												}
											}
											mdchild = mdchild->getNextChild();
										}
									}
								}
									break;
								default:
								{
									LogMessage("Unknown CML element in OpenCMLFile: %s", child->getName());
								}
									break;
							}
						}
						if (result <= 0) result = 1;
					}
					break;
					case MoleculeElement:
						lFrame->ReadCMLMolecule(root);
						if (UseAutoBond && (result<10))	//setup bonds, if needed
							lFrame->SetBonds(Prefs, true, ProgressInd);
						if (result <= 0) result = 1;
					break;
					default:
						MessageAlert("Unknown root element.");
						errors++;
				}
			} else {
				MessageAlert("The CML file is damaged or incomplete: it is not complete XML.");
				errors++;
			}
		} else {
			errors++;
			MessageAlert("An error occured parsing cml file");
		}
	} catch (UserCancel) {
		errors++;
	} catch (const DataError & error) {
		MessageAlert(
			(std::string("The CML file is damaged or incomplete: ") + error.what()).c_str());
		errors++;
	} catch (...) {
		MMP_LOG_CAUGHT("Reading the CML file");
		MessageAlert("XML Exception");
		errors++;
	}

	SetCurrentFrame(targetFrameNum);
	if (errors > 0) {
		result = 0;
	}
	return result;
}

void WindowData::ReadXML(XMLElement * parent) {
	XMLElementList children = parent->getChildren();
	bool temp;
	for (int i=0; i < children.length(); i++) {
		XMLElement * child = children.item(i);
		MMP_WindowDataNS childName;
		if (CML_convert(child->getName(), childName)) {
			switch (childName) {
				case MMP_WinDataMolWin:
					child->getRectAttribute(MolWinRect);
					Validate(MolWinRect);
					break;
				case MMP_WinDataBondsWin:
					child->getRectAttribute(BondsWinRect);
					Validate(BondsWinRect);
					if (child->getAttributeValue(kVisibleXML,temp))
						BondsVis = temp;
					break;
				case MMP_WinDataCoordsWin:
					child->getRectAttribute(CoordsWinRect);
					Validate(CoordsWinRect);
					if (child->getAttributeValue(kVisibleXML,temp))
						CoordsVis = temp;
					break;
				case MMP_WinDataEnergyWin:
					child->getRectAttribute(EnergyWinRect);
					Validate(EnergyWinRect);
					if (child->getAttributeValue(kVisibleXML,temp))
						EnergyVis = temp;
					break;
				case MMP_WinDataFreqWin:
					child->getRectAttribute(FreqWinRect);
					Validate(FreqWinRect);
					if (child->getAttributeValue(kVisibleXML,temp))
						FreqVis = temp;
					break;
				case MMP_WinDataSurfacesWin:
					child->getRectAttribute(SurfacesWinRect);
					Validate(SurfacesWinRect);
					if (child->getAttributeValue(kVisibleXML,temp))
						SurfacesVis = temp;
					break;
				case MMP_WinDataInputBWin:
					child->getRectAttribute(InputBuilderRect);
					Validate(InputBuilderRect);
					if (child->getAttributeValue(kVisibleXML,temp))
						InputBVis = temp;
					break;
				case MMP_WinDataPrefWin:
					child->getRectAttribute(PreferenceWinRect);
					Validate(PreferenceWinRect);
					if (child->getAttributeValue(kVisibleXML,temp))
						PrefVis = temp;
					break;
				case MMP_WinDataZMatWin:
					child->getRectAttribute(ZMatRect);
					Validate(ZMatRect);
					if (child->getAttributeValue(kVisibleXML,temp))
						ZMatVis = temp;
					break;
				default:
				{
					LogMessage("Unknown CML element in WindowData::ReadXML: %s", child->getName());
				}
					break;
			}
		}
	}
}
namespace {

/// The numbers of an element's text, separated by spaces. Empty if one of them is not.
std::vector<double> SpectrumNumbers(const XMLElement & element) {
	std::vector<double> result;
	const char * text = element.getValue();
	while (text && *text) {
		char * end;
		const double value = strtod(text, &end);
		if (end == text) return {};
		result.push_back(value);
		text = end;
		while (*text == ' ') text++;
	}
	return result;
}

/// What Frame::WriteCMLFrame wrote. A damaged entry drops all of it: the per-atom
/// lists are matched to the atoms by their order.
mmp::SpectrumData ReadSpectraXML(XMLElement * element) {
	mmp::SpectrumData spectra;
	XMLElementList children = element->getChildren();
	for (int i = 0; i < children.length(); i++) {
		const XMLElement * child = children.item(i);
		const std::string name = child->getName();
		const std::vector<double> numbers = SpectrumNumbers(*child);
		if (name == "excitation" && numbers.size() == 2) {
			mmp::ElectronicState state;
			state.energyEv = numbers[0];
			state.oscillatorStrength = numbers[1];
			child->getAttributeValue("number", state.number);
			if (const char * spin = child->getAttributeValue("spin")) state.spin = spin;
			spectra.states.push_back(std::move(state));
		} else if (name == "shielding" && numbers.size() == 2) {
			spectra.shieldings.push_back({numbers[0], numbers[1]});
		} else if (name == "isotope") {
			spectra.isotopes.emplace_back(child->getValue() ? child->getValue() : "");
		} else if (name == "couplings" && !numbers.empty()) {
			spectra.couplings = numbers;
		} else {
			LogMessage("Damaged spectrum data was dropped.");
			return {};
		}
	}
	return spectra;
}

/// The atom indices of an element's text, separated by spaces. Empty if one of
/// them is not an index.
std::vector<long> AtomIndices(const XMLElement & element) {
	std::vector<long> result;
	const char * text = element.getValue();
	while (text && *text) {
		char * end;
		const long value = strtol(text, &end, 10);
		if (end == text || (*end && *end != ' ')) return {};
		result.push_back(value);
		text = end;
		while (*text == ' ') text++;
	}
	return result;
}

/// What Frame::WriteCMLFrame wrote. Damage drops all of it: a fragmentation with
/// a part missing would cut other bonds than the calculation did. The indices
/// are checked against the atoms by Frame::SetFragmentation.
mmp::Fragmentation ReadFragmentsXML(XMLElement * element) {
	mmp::Fragmentation fragmentation;
	const char * caps = element->getAttributeValue("caps");
	fragmentation.hydrogenCaps = caps && std::string(caps) == "hydrogen";
	XMLElementList children = element->getChildren();
	for (int i = 0; i < children.length(); i++) {
		const XMLElement * child = children.item(i);
		const std::string name = child->getName();
		const std::vector<long> indices = AtomIndices(*child);
		if (name == "fragment" && !indices.empty()) {
			mmp::Fragment fragment;
			fragment.atoms = indices;
			child->getAttributeValue("charge", fragment.charge);
			child->getAttributeValue("multiplicity", fragment.multiplicity);
			fragmentation.fragments.push_back(std::move(fragment));
		} else if (name == "listedBonds" && !indices.empty() && indices.size() % 2 == 0) {
			for (std::size_t j = 0; j < indices.size(); j += 2)
				fragmentation.listedBonds.emplace_back(indices[j], indices[j + 1]);
		} else {
			LogMessage("Damaged fragment data was dropped.");
			return {};
		}
	}
	return fragmentation;
}

} // namespace

bool Frame::ReadCMLMolecule(XMLElement * mol) {
	//parse the contents of a Molecule element, each molecule is a different frame
	
	std::map<std::string, long> idList; //map of ids to atom index
	XMLElementList children = mol->getChildren();
	for (int i=0; i < children.length(); i++) {
		XMLElement * child = children.item(i);
		CML_Element childname;
		if (CML_convert(child->getName(), childname)) {
			switch (childname) {
				case AtomArrayElement:	//This can contain atom defs in several different forms
					ParseAtomArray(child, idList);
					break;
				case AtomElement:	//Simple single atom element
					ParseAtomXML(child, idList);
					break;
				case BondArrayElement:
					ParseBondArrayXML(child, idList);
					break;
				case BondElement:
					ParseBondXML(child, idList);
					break;
				case ListElement:
				{
					XMLElementList listChildren = child->getChildren();
					for (int j=0; j<listChildren.length(); j++) {
						XMLElement * listChild = listChildren.item(j);
						MMP_MolListNameSpace listChildName;
						if (CML_convert(listChild->getName(), listChildName)) {
							switch (listChildName) {
								case MMP_ScalarElement:
								{
									const char * title = listChild->getAttributeValue(CML_convert(titleAttr));
									if (title) {
										MMP_NameSpace mmpName;
										if (CML_convert(title, mmpName)) {
											switch (mmpName) {
												case MMP_Energy:
												{
													double temp;
													if (listChild->getDoubleValue(temp))
														Energy = temp;
												}
													break;
												case MMP_KineticEnergy:
												{
													double temp;
													if (listChild->getDoubleValue(temp))
														SetEnergy(temp,
																  TypeOfEnergy::KineticEnergy);
												}
													break;
												case MMP_MP2Energy:
												{
													double temp;
													if (listChild->getDoubleValue(temp))
														SetMP2Energy(temp);
												}
													break;
												case MMP_RHFEnergy: {
													double temp;
													if (listChild->getDoubleValue(temp))
														SetEnergy(temp, TypeOfEnergy::RHFEnergy);
												} break;
												case MMP_UHFEnergy: {
													double temp;
													if (listChild->getDoubleValue(temp))
														SetEnergy(temp, TypeOfEnergy::UHFEnergy);
												} break;
												case MMP_DFTEnergy: {
													double temp;
													if (listChild->getDoubleValue(temp))
														SetEnergy(temp, TypeOfEnergy::DFTEnergy);
												} break;
												case MMP_CCSDEnergy: {
													double temp;
													if (listChild->getDoubleValue(temp))
														SetEnergy(temp, TypeOfEnergy::CCSDEnergy);
												} break;
												case MMP_CCSDTEnergy: {
													double temp;
													if (listChild->getDoubleValue(temp))
														SetEnergy(temp,
																  TypeOfEnergy::CCSDPTPEnergy);
												} break;
												case MMP_ROHFEnergy: {
													double temp;
													if (listChild->getDoubleValue(temp))
														SetEnergy(temp, TypeOfEnergy::ROHFEnergy);
												} break;
												case MMP_GVBEnergy: {
													double temp;
													if (listChild->getDoubleValue(temp))
														SetEnergy(temp, TypeOfEnergy::GVBEnergy);
												} break;
												case MMP_MCSCFEnergy: {
													double temp;
													if (listChild->getDoubleValue(temp))
														SetEnergy(temp, TypeOfEnergy::MCSCFEnergy);
												} break;
												case MMP_CIEnergy: {
													double temp;
													if (listChild->getDoubleValue(temp))
														SetEnergy(temp, TypeOfEnergy::CIEnergy);
												} break;
												case MMP_Time:
												{
													double temp;
													if (listChild->getDoubleValue(temp))
														time = temp;
												}
													break;
												case MMP_ReactionCoord:
												{
													long temp;
													if (listChild->getLongValue(temp))
														IRCPt = temp;
												}
													break;
												default:
												{
													LogMessage("Unknown CML element in Frame::ReadCMLMolecule: %s", child->getName());
												}
													break;
											}
										}
									}
								}
									break;
								case MMP_AtomAttrArrayElement:	//"extra" atom attributes
									ParseAtomAttributeArrayXML(listChild, idList);
									break;
								case MMP_BondArrayElement:
									ParseBondArrayXML(listChild, idList);
									break;
								case MMP_Gradient:
									if (!Gradient) Gradient = std::make_unique<GradientData>();
									Gradient->ReadXML(listChild);
									break;
								case MMP_NormalModes:
									if (!Vibs) Vibs = std::make_unique<VibRec>();
									Vibs->ReadXML(listChild, GetNumAtoms());
									if (Vibs->GetNumModes() < 0) { //damaged
										MMP_LOG_WARNING(
											"The normal modes do not fit their count and "
											"were dropped.");
										//The labels stay, without modes; the frame text shows one.
										Vibs->NumModes = Vibs->CurrentMode = 0;
										Vibs->NormMode.clear();
										if (Vibs->Frequencies.empty()) Vibs.reset();
									}
									break;
								case MMP_Spectra: {
									mmp::SpectrumData spectra = ReadSpectraXML(listChild);
									if (!SetSpectrumData(std::move(spectra)))
										LogMessage("The spectrum data does not fit the atoms and "
												   "was dropped.");
								} break;
								case MMP_Fragments:
									if (!SetFragmentation(ReadFragmentsXML(listChild)))
										LogMessage("The fragments do not fit the atoms and were "
												   "dropped.");
									break;
								case MMP_OrbitalSet:
								{
									auto orbset = std::make_unique<OrbitalRec>();
									if (orbset->ReadXML(listChild))
										AddOrbitalSet(std::move(orbset));
								}
									break;
								case MMP_SurfaceDescription:
								{
									AppendSurface(std::unique_ptr<Surface>(Surface::ReadSurface(listChild)));
								}
									break;
								default:
								{
									LogMessage("Unknown CML element in Frame::ReadCMLMolecule: %s", child->getName());
								}
									break;
							}
						}
					}
				}
					break;
				default:
				{
					LogMessage("Unknown CML element in Frame::ReadCMLMolecule: %s", child->getName());
				}
					break;
			}
		}
	}
	
	return true;
}
void Frame::ParseAtomArray(XMLElement * arrayXML, std::map<std::string, long> & idList) {
	//The atom information can be in the form of Atom subelements or (gross) string attributes.
	const char * etype = NULL, *xcoord = NULL, *ycoord = NULL, *zcoord=NULL, *idresult=NULL;
	//Parse the subelements
	XMLElementList children = arrayXML->getChildren();
	for (int i=0; i<children.length(); i++) {
		XMLElement * child = children.item(i);
		if (child != NULL) {
			const char * nm = child->getName();
			if (nm != NULL) {
				CML_Element elem;
				if (CML_convert(nm, elem)) {
					switch (elem) {
						case AtomElement:	//Hopefully most stuff uses this path
							ParseAtomXML(child, idList);
							break;
						case StringArrayElement:
						{
							const char * attType = child->getAttributeValue(CML_convert(builtinAttr));
							if (attType) {
								CML_Attribute attr;
								if (CML_convert(attType, attr)) {
									switch (attr) {
										case elementTypeAttr:
											etype = child->getValue();
											break;
										case atomIdAttr:
											idresult = child->getValue();
											break;
										default:
										{
											LogMessage("Unknown CML element in Frame::ParseAtomArray: %s", child->getName());
										}
											break;
									}
								}
							}
						}
							break;
						case FloatArrayElement:
						{
							const char * attType = child->getAttributeValue(CML_convert(builtinAttr));
							if (attType) {
								CML_Attribute attr;
								if (CML_convert(attType, attr)) {
									switch (attr) {
										case X3Attr:
											xcoord = child->getValue();
											break;
										case Y3Attr:
											ycoord = child->getValue();
											break;
										case Z3Attr:
											zcoord = child->getValue();
											break;
										default:
										{
											LogMessage("Unknown CML element in Frame::ParseAtomArray: %s", child->getName());
										}
											break;
									}
								}
							}
						}
							break;
						case IntegerArrayElement:
							break;
						default:
						{
							LogMessage("Unknown CML element in Frame::ParseAtomArray: %s", child->getName());
						}
							break;
					}
				}
			}
		}
	}
	
	//Look for ugly attribute based strings
	if (etype == NULL)
		etype = arrayXML->getAttributeValue(CML_convert(elementTypeAttr));
	if (etype != NULL) {
		if (xcoord == NULL)
			xcoord = arrayXML->getAttributeValue(CML_convert(X3Attr));
		if (ycoord == NULL)
			ycoord = arrayXML->getAttributeValue(CML_convert(Y3Attr));
		if (zcoord == NULL)
			zcoord = arrayXML->getAttributeValue(CML_convert(Z3Attr));
		if ((xcoord!=NULL)&&(ycoord!=NULL)&&(zcoord!=NULL)) {
			// Each token is at most as long as its whole attribute string; the +1 holds the NUL.
			std::vector<char> xcstr(strlen(xcoord) + 1);
			std::vector<char> ycstr(strlen(ycoord) + 1);
			std::vector<char> zcstr(strlen(zcoord) + 1);
			std::vector<char> etstr(strlen(etype) + 1);
			std::vector<char> idstr(1);
			if (idresult == NULL)
				idresult = arrayXML->getAttributeValue("atomID");
			if (idresult != NULL) {
				idstr.assign(strlen(idresult) + 1, '\0');
			}
			
			int nchar=0;
			long xpos=0, ypos=0, zpos=0, etpos=0, idpos=0;

			bool done=false;
			int atomType=0;
			CPoint3D atomPos;
			while (!done) {
				int n1 = sscanf(&(xcoord[xpos]), "%s%n", xcstr.data(), &nchar);
				xpos += nchar;
				int n2 = sscanf(&(ycoord[ypos]), "%s%n", ycstr.data(), &nchar);
				ypos += nchar;
				int n3 = sscanf(&(zcoord[zpos]), "%s%n", zcstr.data(), &nchar);
				zpos += nchar;
				int n4 = sscanf(&(etype[etpos]), "%s%n", etstr.data(), &nchar);
				etpos += nchar;
				int n5=0;
				if (idresult != NULL) {
					n5 = sscanf(&(idresult[idpos]), "%s%n", idstr.data(), &nchar);
					//The ids may run out before the atoms do; %n is then not stored.
					if (n5 == 1) idpos += nchar;
				}
				if ((n1!=1)||(n2!=1)||(n3!=1)||(n4!=1)) break;
				atomType = ::SetAtomType((const unsigned char *)etstr.data());
				if (atomType > 0) {
					atomPos = ReadCoordinates(xcstr.data(), ycstr.data(), zcstr.data());
					AddAtom(atomType, atomPos);
					if (n5 == 1) {
						idList[idstr.data()] = GetNumAtoms() - 1;
					} else {
						//This can't be matched in the future, but we have to add something to keep the numbering right
						std::ostringstream t;
						t << idList.size();
						idList[t.str()] = GetNumAtoms() - 1;
					}
				}
			}
		}
	}
}
void Frame::ParseAtomAttributeArrayXML(XMLElement * arrayXML, const std::map<std::string, long> & idList) {
	//The atom information can be in the form of Atom subelements or (gross) string attributes.
	//Parse the subelements
	XMLElementList children = arrayXML->getChildren();
	for (int i=0; i<children.length(); i++) {
		XMLElement * child = children.item(i);
		if (child != NULL) {
			const char * nm = child->getName();
			if (nm != NULL) {
				CML_Element elem;
				if (CML_convert(nm, elem)) {
					if (elem == AtomElement) {
						const char * idresult = child->getAttributeValue(CML_convert(IdAttr));
						if (!idresult) continue;
						long atomId=-1;
						const std::map<std::string, long>::const_iterator it = idList.find(idresult);
						if (it != idList.end()) {
							atomId = it->second;
						}
						if ((atomId>=0)&&(atomId<GetNumAtoms())) {
							bool temp;
							if (child->getAttributeValue(CML_convert(selectedAttr),temp))
								SetAtomSelection(atomId, temp);
							if (child->getAttributeValue(CML_convert(invisibleAttr),temp))
								Atoms[atomId].SetInvisibility(temp);
							if (child->getAttributeValue(CML_convert(symmetryUniqueAttr),temp))
								Atoms[atomId].IsSymmetryUnique(temp);
							if (child->getAttributeValue(CML_convert(SIMOMMFlagAttr),temp))
								Atoms[atomId].IsSIMOMMAtom(temp);
							long templ;
							if (child->getAttributeValue(CML_convert(effectiveFragmentIdAttr),templ)) {
								if (templ>0) {
									Atoms[atomId].IsEffectiveFragment(true);
									Atoms[atomId].SetFragmentNumber(templ);
								}
							}
							if (child->getAttributeValue(CML_convert(coordinationNumberAttr),templ))
								Atoms[atomId].SetCoordinationNumber(templ);
							if (child->getAttributeValue(CML_convert(lonePairCountAttr),templ))
								Atoms[atomId].SetLonePairCount(templ);
						}
					}
				}
			}
		}
	}
}

bool Frame::ParseAtomXML(XMLElement * atomXML, std::map<std::string, long> & idList) {
	int atomType=0;
	CPoint3D atomPos;
	bool	good=false;
	
	//Look for CML2 stuff first, all attributes
	// <atom id="a1" elementType="C" x3="-0.0167" y3="1.3781" z3="0.0096"/>

	const char * et = atomXML->getAttributeValue(CML_convert(elementTypeAttr));
	if (et != NULL) {	//I think the presence of "elementType" as an attribute should signal CML2
		atomType = ::SetAtomType((const unsigned char *)et);
		if (atomType > 0) {//good element name
			const char * xcoord = atomXML->getAttributeValue(CML_convert(X3Attr));
			const char * ycoord = atomXML->getAttributeValue(CML_convert(Y3Attr));
			const char * zcoord = atomXML->getAttributeValue(CML_convert(Z3Attr));
			if ((xcoord!=NULL)&&(ycoord!=NULL)&&(zcoord!=NULL)) {
				atomPos = ReadCoordinates(xcoord, ycoord, zcoord);
				AddAtom(atomType, atomPos);
				good = true;
			}
		}
	} else {	//parse CML1 style like:
				// <string builtin="elementType">C</string>
				// <float builtin="x3">1.1709</float>
				// <float builtin="y3">2.0855</float>
				// <float builtin="z3">0.0021</float>
		XMLElementList strList = atomXML->getElementsByName("string");
		if (strList.length() > 0) {
			for (int i=0; i< strList.length(); i++) {
				XMLElement * strElem = strList.item(i);
				const char * typ = strElem->getAttributeValue("builtin");
				if (typ != NULL) {
					if (! strcmp(typ, "elementType")) {
						et = strElem->getValue();
						if (et != NULL) {
							atomType = ::SetAtomType((const unsigned char *)et);
							if (atomType > 0) {
								const char * xcoord=NULL, * ycoord=NULL, *zcoord=NULL;
								XMLElementList flList = atomXML->getElementsByName("float");
								for (int j=0; j<flList.length(); j++) {
									XMLElement * flElem = flList.item(j);
									typ = flElem->getAttributeValue("builtin");
									if (typ != NULL) {
										CML_Attribute attrType;
										if (CML_convert(typ, attrType)) {
											switch (attrType) {
												case X3Attr:
													xcoord = flElem->getValue();
													break;
												case Y3Attr:
													ycoord = flElem->getValue();
													break;
												case Z3Attr:
													zcoord = flElem->getValue();
													break;
												default:
												{
													LogMessage("Unknown CML element in Frame::ParseAtomXML: %s", flElem->getName());
												}
													break;
											}
										}
									}
								}
								//Did we find x, y and z coords?
								if ((xcoord!=NULL)&&(ycoord!=NULL)&&(zcoord!=NULL)) {
									atomPos = ReadCoordinates(xcoord, ycoord, zcoord);
									AddAtom(atomType, atomPos);
									good = true;
									break;	//break out of the string loop
								}
							}
						}
					}
				}
			}
		}
	}
	if (good) {	//grab the atom id, if present
		const char * idresult = atomXML->getAttributeValue("id");
		if (idresult != NULL) {
			idList[idresult] = GetNumAtoms() - 1;
		} else {
			std::ostringstream t;
			t << idList.size();
			idList[t.str()] = GetNumAtoms() - 1;
		}
	}
	return good;
}
void Frame::ParseBondArrayXML(XMLElement * arrayXML, const std::map<std::string, long> & idList) {
	const char * ordrref=NULL, *atmref1=NULL, *atmref2=NULL;
	int nrefs=0;
	//Look for Bond subelements
	XMLElementList children = arrayXML->getChildren();
	for (int i=0; i<children.length(); i++) {
		XMLElement * child = children.item(i);
		if (child != NULL) {
			const char * nm = child->getName();
			if (nm != NULL) {
				CML_Element elem;
				if (CML_convert(nm, elem)) {
					switch (elem) {
						case BondElement:	//Hopefully most stuff uses this path
							ParseBondXML(child, idList);
							break;
						case StringArrayElement:
						{
							const char * attType = child->getAttributeValue(CML_convert(builtinAttr));
							if (attType) {
								CML_Attribute attr;
								if (CML_convert(attType, attr)) {
									switch (attr) {
										case atomRefAttr:
											if (nrefs == 0) {
												atmref1 = child->getValue();
												nrefs++;
											} else if (nrefs == 1) {
												atmref2 = child->getValue();
												nrefs++;
											}
											break;
										case orderAttr:
											ordrref = child->getValue();
											break;
										default:
										{
											LogMessage("Unknown CML element in Frame::ParseBondrray: %s", child->getName());
										}
											break;
									}
								}
							}
						}
							break;
						default:
						{
							LogMessage("Unknown CML element in Frame::ParseBondArray: %s", child->getName());
						}
							break;
					}
				}
			}
		}
	}
	// Check for ugly attribute arrays
	if (atmref1 == NULL)
		atmref1 = arrayXML->getAttributeValue(CML_convert(atomRef1Attr));
	if (atmref2 == NULL)
		atmref2 = arrayXML->getAttributeValue(CML_convert(atomRef2Attr));
	if ((atmref1 != NULL)&&(atmref2 != NULL)) {
		if (ordrref == NULL)
			ordrref = arrayXML->getAttributeValue(CML_convert(orderAttr));
		long ar1pos=0, ar2pos=0, ordpos=0;
		int nchar;
		std::vector<char> atm1(strlen(atmref1) + 1);
		std::vector<char> atm2(strlen(atmref2) + 1);	// sized from its own string, not atmref1's
		std::vector<char> ordr(ordrref != NULL ? strlen(ordrref) + 1 : 1);
		bool done = false;
		while (!done) {
			int n1 = sscanf(&(atmref1[ar1pos]), "%s%n", atm1.data(), &nchar);
			ar1pos += nchar;
			int n2 = sscanf(&(atmref2[ar2pos]), "%s%n", atm2.data(), &nchar);
			ar2pos += nchar;
			if ((n1!=1)||(n2!=1)) break;
			long id1=-1, id2=-1;
			std::map<std::string, long>::const_iterator it = idList.find(atm1.data());
			if (it != idList.end()) {
				id1 = it->second;
			}
			it = idList.find(atm2.data());
			if (it != idList.end()) {
				id2 = it->second;
			}
			BondOrder b = BondOrder::kSingleBond;
			//Bonds beyond the end of the order list are single, as without one.
			if (ordrref && sscanf(&(ordrref[ordpos]), "%s%n", ordr.data(), &nchar) == 1) {
				ordpos += nchar;
				if (! CML_convert(ordr.data(), b)) {
					if (b == BondOrder::kUnknownBond) continue;
				}
			}
			if (BondExists(id1, id2) < 0) {	//avoid duplicate bonds
				AddBond(id1, id2, b);
			}
		}
	}
}

bool Frame::ParseBondXML(XMLElement * bondXML, const std::map<std::string, long> & idList) {
	// <bond id="a1" atomRefs2="a1 a2" order="S"/>
	
	const char * et = bondXML->getAttributeValue(CML_convert(atomRefs2Attr));
	if (et != NULL) {
		size_t len = strlen(et);
		if (len > 0) {
			const char * order = bondXML->getAttributeValue(CML_convert(orderAttr));
			BondOrder b = BondOrder::kSingleBond;
			CML_convert(order, b);
			if (b != BondOrder::kUnknownBond) {
				std::vector<char> atm1(len + 1);
				std::vector<char> atm2(len+1);
				if (sscanf(et, "%s %s", atm1.data(), atm2.data()) == 2) {
					long id1=-1, id2=-1;
					std::map<std::string, long>::const_iterator it = idList.find(atm1.data());
					if (it != idList.end()) {
						id1 = it->second;
					}
					it = idList.find(atm2.data());
					if (it != idList.end()) {
						id2 = it->second;
					}
					if (BondExists(id1, id2) < 0) {	//avoid duplicate bonds
						AddBond(id1, id2, b); 
					}
				}
			}
		}
	} else { // CML1 style bond info
			// <bond>
			//   <string builtin="atomRef">a1</string>
			//   <string builtin="atomRef">a2</string>
			//   <string builtin="order">1</string>
			// </bond>
		XMLElementList strList = bondXML->getElementsByName("string");
		if (strList.length() > 0) {
			long id1, id2, nrefs=0;
			BondOrder b = BondOrder::kSingleBond;
			for (int i=0; i<strList.length(); i++) {
				XMLElement * child = strList.item(i);
				if (child != NULL) {
					const char * attvalue = child->getAttributeValue(CML_convert(builtinAttr));
					CML_Attribute att;
					if (CML_convert(attvalue, att)) {
						const char * value = child->getValue();
						switch (att) {
							case atomRefAttr: {
								if (!value) break;	// <string builtin="atomRef"/> names no atom
								std::map<std::string, long>::const_iterator it = idList.find(value);
								if (it != idList.end()) {
									if (nrefs==0) {
										id1 = it->second;
										nrefs++;
									} else if (nrefs==1) {
										id2 = it->second;
										nrefs++;
									}
								}
							}
								/* for (unsigned int j=0; j<idList.size(); j++) {
									if (!strcmp(value, idList[j])) {
										if (nrefs==0) {
											id1 = j;
											nrefs++;
										} else if (nrefs==1) {
											id2 = j;
											nrefs++;
										}
										break;
									}
								}
								 */
								break;
							case orderAttr:
								CML_convert(value, b);
								break;
							default:
							{
								LogMessage("Unknown CML element in Frame::ParseBondXML: %s", child->getName());
							}
								break;
						}
					}
				}
			}
			if (nrefs >= 2) {	//technically more than 2 means invalid XML
				if (BondExists(id1, id2) < 0) {	//avoid duplicate bonds
					AddBond(id1, id2, b); 
				}
			}
		}
	}
	return true;
}
