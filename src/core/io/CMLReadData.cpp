/*
 *  (c) 2005 Iowa State University
 *      see the LICENSE file in the top level directory
 */
/* CML file reading routines: internals, basis, gradient, vibrations, orbitals, annotations (split out of CML.cpp) */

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
#include "InputData.h"
#include "Math3D.h"
#include "Log.h"
#include <cstdlib>
#if defined(WIN32)
#undef AddAtom
#endif

void Internals::ReadXML(XMLElement * parent) {
	XMLElementList children = parent->getChildren();
	{
		for (int i=0; i<children.length(); i++) {
			XMLElement * child = children.item(i);
			const char * name = child->getName();
			if (!strcmp(name, CML_convert(MMP_MOPacStyleInternals))) {
				if (!MOPacStyle) {
					try {
						MOPacStyle = std::make_unique<MOPacInternals>(child);
					} catch (const DataError &) {
						MMP_LOG_WARNING("The internal coordinates do not fit their count or "
										"refer to an atom that is not above, and were dropped.");
					}
				}
			}
		}
	}
}
/// Up to count numbers from the start of text (which may be null), stopping at the first that is
/// not one. Nothing is allocated from count, which comes from the file.
template <class T, class Parse>
static std::vector<T> ReadNumbers(const char * text, long count, Parse parse) {
	std::vector<T> numbers;
	while (text && static_cast<long>(numbers.size()) < count) {
		char * end;
		const T number = static_cast<T>(parse(text, &end));
		if (end == text) break;
		numbers.push_back(number);
		text = end;
	}
	return numbers;
}
MOPacInternals::MOPacInternals(XMLElement * parent) {
	long count = 0;
	if (!parent->getAttributeValue(CML_convert(MMP_MOPacStyleCount), count)) return;
	//There are three coordinates for each atom.
	if (count < 0 || count % 3 != 0) throw DataError();
	const auto integer = [](const char * text, char ** end) { return strtol(text, end, 10); };
	const auto real = [](const char * text, char ** end) { return strtof(text, end); };
	XMLElementList children = parent->getChildren();
	{
		for (int i = 0; i < children.length(); i++) {
			XMLElement * child = children.item(i);
			const char * title = child->getAttributeValue(CML_convert(titleAttr));
			MMP_InternalCoordNS attr;
			if (CML_convert(title, attr)) {
				const char * val = child->getValue();
				switch (attr) {
					case MMP_MOPacStyleConnections:
						ConnectionAtoms = ReadNumbers<long>(val, count, integer);
						break;
					case MMP_MOPacStyleValues:
						Values = ReadNumbers<float>(val, count, real);
						break;
					case MMP_MOPacStyleTypes:
						Type = ReadNumbers<char>(val, count, integer);
						break;
					default: {
						LogMessage("Unknown CML element in MOPacInternals::MOPacInternals: %s",
								   child->getName());
					} break;
				}
			}
		}
	}
	const size_t size = static_cast<size_t>(count);
	if (ConnectionAtoms.size() != size || Values.size() != size || Type.size() != size)
		throw DataError();
	//The connections in use (none for the first atom, one more for each of the next three) are
	//used as atom indexes, and each has to name an atom above the line.
	for (long i = 3; i < count; i++) {
		const long atom = i / 3;
		if (i % 3 < atom && (ConnectionAtoms[i] < 0 || ConnectionAtoms[i] >= atom))
			throw DataError();
	}
	Count = count;
}

/// Whether the element's text could hold rows times columns entries, each at least a character (the
/// last of a list of labels may be empty). The counts come from the file: check them with this before
/// allocating for them.
static bool CountFitsText(const XMLElement & element, long rows, long columns = 1) {
	const char * text = element.getValue();
	if (!text || rows < 0 || columns < 0) return false;
	const long limit = static_cast<long>(strlen(text)) + 1;
	return columns == 0 || rows <= limit / columns;
}
std::unique_ptr<BasisSet> BasisSet::ReadXML(XMLElement * parent) {
	long mlength=0, nshells=0, nfuncs=0, shellCount=0;
	std::unique_ptr<BasisSet> target;
	XMLElement * BSXML = parent->getFirstChild();
	if (BSXML) {
		if (!strcmp(BSXML->getName(), CML_convert(MMP_BasisSetElement))) {
			BSXML->getAttributeValue(CML_convert(MMP_BSMapLength), mlength);
			BSXML->getAttributeValue(CML_convert(MMP_BSNumShells), nshells);
			BSXML->getAttributeValue(CML_convert(MMP_BSNumFunctions), nfuncs);
			try {
				if ((mlength>0)&&(nshells>0)) {
					//Both counts are allocated for, so the elements must be able to hold them.
					long shellElements = 0;
					bool mapFits = false;
					const XMLElementList elements = BSXML->getChildren();
					for (int i = 0; i < elements.length(); i++) {
						const XMLElement * child = elements.item(i);
						const char * title = child->getAttributeValue(CML_convert(titleAttr));
						MMP_BasisSetNS attr;
						if (!strcmp(child->getName(), CML_convert(MMP_BasisShell)))
							shellElements++;
						else if (!strcmp(child->getName(), CML_convert(ArrayElement)) && title &&
								 CML_convert(title, attr) && attr == MMP_BSMap)
							mapFits = CountFitsText(*child, mlength);
					}
					if (nshells > shellElements || !mapFits) throw DataError();
					target = std::make_unique<BasisSet>(mlength, nshells);
					target->NumFuncs = nfuncs;
					target->NumShells = nshells;
					target->MapLength = mlength;
					XMLElementList children = BSXML->getChildren();
					{
						for (int i=0; i<children.length(); i++) {
							XMLElement * child = children.item(i);
							if (!strcmp(child->getName(), CML_convert(MMP_BasisShell))) {
								BasisShell temp;
								target->Shells.push_back(temp);
								target->Shells[shellCount].ReadXML(child);
								shellCount++;
							} else if (!strcmp(child->getName(), CML_convert(ArrayElement))) {
								const char * title = child->getAttributeValue(CML_convert(titleAttr));
								MMP_BasisSetNS attr;
								if (CML_convert(title, attr)) {
									switch (attr) {
										case MMP_BSMap:
										{
											int nchar, pos=0;
											const char * val = child->getValue();
											if (!val) throw DataError();
											for (int iBS=0; iBS<mlength; iBS++) {
												long is, ie;
												if (sscanf(&(val[pos]), "%ld %ld%n", &is, &ie, &nchar) != 2) throw DataError();
												target->BasisMap[2*iBS] = is;
												target->BasisMap[2*iBS+1] = ie;
												pos += nchar;
											}
										}
											break;
										case MMP_BSNucCharge:
										{
											int nchar, pos=0;
											const char * val = child->getValue();
											if (!val) throw DataError();
											for (int iNC=0; iNC<mlength; iNC++) {
												long ic;
												if (sscanf(&(val[pos]), "%ld%n", &ic, &nchar) != 1) throw DataError();
												target->NuclearCharge[iNC] = ic;
												pos += nchar;
											}
											target->goodCharges = true;
										}
											break;
										default:
										{
											LogMessage("Unknown CML element in BasisSet::ReadXML: %s", child->getName());
										}
											break;
									}
								}
							}
						}
					}
				}
			} catch (const DataError & error) {
				target.reset();
			}
		}
	}
	return target;
}
void BasisShell::ReadXML(XMLElement * parent) {
	long temp;
	if (parent->getAttributeValue(CML_convert(MMP_BSShellType), temp)) ShellType = temp;
	else throw DataError();
	if (parent->getAttributeValue(CML_convert(MMP_BSNumPrims), temp)) {
		if (temp <= 0 || temp > std::numeric_limits<short>::max()) throw DataError();
		NumPrims = temp;
		XMLElementList children = parent->getChildren();
		{
			for (int i=0; i<children.length(); i++) {
				XMLElement * child = children.item(i);
				if (!strcmp(child->getName(), CML_convert(ArrayElement))) {
					const char * attrnm = child->getAttributeValue(CML_convert(titleAttr));
					if (attrnm) {
						MMP_BasisSetNS attr;
						if (CML_convert(attrnm, attr)) {
							const char * val = child->getValue();
							int pos=0, nchar;
							switch (attr) {
								case MMP_BSExponent:
								{
									float tempexp;
									for (int j=0; j<NumPrims; j++) {
										if (!val || sscanf(&(val[pos]), "%f%n", &tempexp, &nchar) != 1) throw DataError();
										Exponent.push_back(tempexp);
										pos += nchar;
									}
								}
									break;
								case MMP_BSNormCoef:
								{
									int length = NumPrims;
									if (ShellType < 0) length *= 2;
									float tempcoef;
									for (int j=0; j<length; j++) {
										if (!val || sscanf(&(val[pos]), "%f%n", &tempcoef, &nchar) != 1) throw DataError();
										NormCoef.push_back(tempcoef);
										pos += nchar;
									}
								}
									break;
								case MMP_BSInputCoef:
								{
									int length = NumPrims;
									if (ShellType < 0) length *= 2;
									float tempcoef;
									for (int j=0; j<length; j++) {
										if (!val || sscanf(&(val[pos]), "%f%n", &tempcoef, &nchar) != 1) throw DataError();
										InputCoef.push_back(tempcoef);
										pos += nchar;
									}
								}
									break;
								default:
								{
									LogMessage("Unknown CML element in BasisShell::ReadXML: %s", child->getName());
								}
									break;
							}
						}
					}
				}
			}
		}
	} else throw DataError();
	//Every primitive needs an exponent and a coefficient, two for an L shell.
	const size_t primitives = static_cast<size_t>(NumPrims);
	if (Exponent.size() < primitives || NormCoef.size() < (ShellType < 0 ? 2 : 1) * primitives)
		throw DataError();
}
void GradientData::ReadXML(XMLElement * grad) {
	XMLElementList children = grad->getChildren();
	{
		for (int i=0; i<children.length(); i++) {
			XMLElement * child = children.item(i);
			CML_Element childtype;
			if (CML_convert(child->getName(), childtype)) {
				const char * title = child->getAttributeValue(CML_convert(titleAttr));
				if (title) {
					MMP_NameSpace titlename;
					if (CML_convert(title, titlename)) {
						switch (childtype) {
							case ScalarElement:
							{
								switch (titlename) {
									double temp;
									case MMP_RMSGradient:
										if (child->getDoubleValue(temp)) SetRMS((float) temp);
										break;
									case MMP_MaxGradient:
										if (child->getDoubleValue(temp)) SetMaximum((float) temp);
										break;
									default:
									{
										LogMessage("Unknown CML element in GradientData::ReadXML: %s", child->getName());
									}
										break;
								}
							}
								break;
							case MatrixElement:
								if (titlename == MMP_CartesianGradient) {
									long cols, rows;
									if (child->getAttributeValue(CML_convert(columnsAttr), cols)) {
										if (cols == 3) {	//should always be exactly 3 cols
											if (child->getAttributeValue(CML_convert(rowsAttr), rows)) {
												const char * value = child->getValue();
												if (rows > 0 && CountFitsText(*child, rows)) {
													CartesianGradient.assign(static_cast<size_t>(rows), CPoint3D());
													int pos = 0, nchar;
													for (int j=0; j<rows; j++) {
														int count = sscanf(&(value[pos]), "%f %f %f%n",
																		   &(CartesianGradient[j].x),
																		   &(CartesianGradient[j].y),
																		   &(CartesianGradient[j].z), &nchar);
														if (count != 3) { //%n is then not stored
															CartesianGradient.clear();
															break;
														}
														pos += nchar;
													}
													DeriveSummaryFromVectors();
												}
											}
										}
									}
								}
								break;
							default:
							{
								LogMessage("Unknown CML element in GradientData::ReadXML: %s", child->getName());
							}
								break;
						}
					}
				}
			}
		}
	}
}
void VibRec::ReadXML(XMLElement * vibs, const long & NumAtoms) {
	XMLElementList children = vibs->getChildren();
	{
		//Files written before the attribute became a valid XML name call it "Number Modes".
		if (vibs->getAttributeValue(CML_convert(MMP_NormalModesCount), NumModes) ||
				vibs->getAttributeValue("Number Modes", NumModes)) {
			for (int i=0; i<children.length(); i++) {
				XMLElement * child = children.item(i);
				CML_Element childtype;
				if (CML_convert(child->getName(), childtype)) {
					const char * title = child->getAttributeValue(CML_convert(titleAttr));
					if (title) {
						MMP_VibRecNameSpace titlename;
						if (CML_convert(title, titlename)) {
							switch (childtype) {
								case ScalarElement:
								{
									switch (titlename) {
										long temp;
										case MMP_CurrentMode:
											if (child->getLongValue(temp)) CurrentMode = temp;
											break;
										default:
										{
											LogMessage("Unknown CML element in VibRec::ReadXML: %s", child->getName());
										}
											break;
									}
								}
									break;
								case MatrixElement:
									if (titlename == MMP_VibNormalModes) {
										long cols, rows;
										if (child->getAttributeValue(CML_convert(columnsAttr), cols)) {
											if (cols == 3) {	//should always be exactly 3 cols
												if (child->getAttributeValue(CML_convert(rowsAttr), rows)) {
													if (rows > 0) {
														const char * value = child->getValue();
														//NumAtoms is 0 for a molecule without atoms, and
														//a modes matrix without text has nothing to parse.
														if (value && (NumAtoms > 0) &&
															(NumModes == (rows / NumAtoms))) {
															int pos = 0;
															CPoint3D temp;
															for (int j=0; j<rows; j++) {
																int nchar = 0;	//%n is not stored when a conversion fails
																int count = sscanf(&(value[pos]), "%f %f %f%n",
																				   &(temp.x),
																				   &(temp.y),
																				   &(temp.z), &nchar);
																if (count != 3) {	//short or garbled: drop all the modes
																	NormMode.clear();
																	break;
																}
																NormMode.push_back(temp);
																pos += nchar;
															}
														}
													}
												}
											}
										}
									}
									break;
								case ArrayElement:
								{
									switch (titlename) {
										case MMP_VibFrequencies:
										{	//The text labels
											const char * v = child->getValue();
											if (v) {
												long len = strlen(v);
												if (Frequencies.empty()) {
													std::ostringstream buf;
													for (int j=0; j<len; j++) {
														if (v[j] != '|') {
															buf << v[j];
														} else {
															Frequencies.push_back(buf.str());
															buf.str("");
														}
													}
													//An empty last label is kept if the count says there is one.
													if (!buf.str().empty() ||
														static_cast<long>(Frequencies.size()) <
															NumModes) {
														Frequencies.push_back(buf.str());
													}
												}
											}
										}
											break;
										case invalidMMPVibRecItem:
											//Files written before the "Symmetry" title existed
											//carry the labels in an array titled "invalid".
											//No other array was ever written with that title.
										case MMP_Symmetry:
										{
											long temp;
											if (child->getAttributeValue(CML_convert(sizeAttr), temp)) {
												//failing the next test indicates a corrupt record.
												if (temp !=NumModes) continue;
												const char * v = child->getValue();
												if (Symmetry.empty() && v) {
													long len = strlen(v);
													std::ostringstream buf;
													for (int j=0; j<len; j++) {
														if (v[j] != ' ') {
															buf << v[j];
														} else {
															Symmetry.push_back(buf.str());
															buf.str("");
														}
													}
													//the last label may be empty, so always keep it
													Symmetry.push_back(buf.str());
													if (static_cast<long>(Symmetry.size()) != NumModes) Symmetry.clear();
												}
											}
										}
											break;
										case MMP_VibIntensity:
										{
											long temp;
											if (child->getAttributeValue(CML_convert(sizeAttr), temp)) {
												//failing the next test indicates a corrupt record.
												if (temp !=NumModes) continue;
												if (Intensities.empty()) {
													temp = child->getFloatArray(NumModes, Intensities);
													if (temp != NumModes) {
														Intensities.resize(0);
													}
												}
											}
										}
											break;
										case MMP_ReducedMass:
										{
											long temp;
											if (child->getAttributeValue(CML_convert(sizeAttr), temp)) {
												//failing the next test indicates a corrupt record.
												if (temp !=NumModes) continue;
												if (ReducedMass.empty()) {
													temp = child->getFloatArray(NumModes, ReducedMass);
													if (temp != NumModes) {
														ReducedMass.resize(0);
													}
												}
											}
										}
											break;
										case MMP_RamanIntensity:
										{
											long temp;
											if (child->getAttributeValue(CML_convert(sizeAttr), temp)) {
												//failing the next test indicates a corrupt record.
												if (temp !=NumModes) continue;
												if (RamanIntensity.empty()) {
													temp = child->getFloatArray(NumModes, RamanIntensity);
													if (temp != NumModes) {
														RamanIntensity.resize(0);
													}
												}
											}
										}
											break;
										case MMP_Depolarization:
										{
											long temp;
											if (child->getAttributeValue(CML_convert(sizeAttr), temp)) {
													//failing the next test indicates a corrupt record.
												if (temp !=NumModes) continue;
												if (Depolarization.empty()) {
													temp = child->getFloatArray(NumModes, Depolarization);
													if (temp != NumModes) {
														Depolarization.resize(0);
													}
												}
											}
										}
											break;
										default:
										{
											LogMessage("Unknown CML element in VibRec::ReadXML: %s", child->getName());
										}
											break;
									}
								}
									break;
								default:
								{
									LogMessage("Unknown CML element in VibRec::ReadXML: %s", child->getName());
								}
									break;
							}
						}
					}
				}
			}
		}
	}
	//The modes are indexed by their count, so there must be that many labels and vectors. A record
	//that falls short is marked by a count of -1, for the frame to deal with.
	if (NumModes < 0 ||
		(NumModes > 0 &&
		 (static_cast<long>(Frequencies.size()) < NumModes ||
		  (NumAtoms > 0 && static_cast<long>(NormMode.size()) / NumAtoms < NumModes))))
		NumModes = -1;
	//The current mode is one of the modes, or the first.
	if (CurrentMode < 0 || CurrentMode >= NumModes) CurrentMode = 0;
}
/// Reads the space separated symmetry labels of CML into count fixed slots of 5 chars, as the
/// rest of the program stores them. A label is cut to 4 characters (the writer and the %4s
/// readers assume that), entries beyond count are ignored, and slots without an entry stay
/// empty.
static void ParseSymmetryLabels(const char * list, long count, std::vector<char> & symbols) {
	symbols.assign((count > 0) ? 5*(size_t) count : 0, 0);
	long pos = 0;
	for (long slot=0; slot<count && list[pos]; slot++) {
		int n=0;
		while (list[pos] && list[pos] != ' ') {
			if (n < 4) symbols[n+5*slot] = list[pos];
			n++;
			pos++;
		}
		while (list[pos]==' ') pos++;
	}
}
bool OrbitalRec::ReadXML(XMLElement * orbset) {
	bool result = false;	//return true only if we get a good, complete element
	const char * otyp = orbset->getAttributeValue(CML_convert(MMP_OrbitalTypeAttr));
	if (otyp) ConvertTypeOfOrbital(otyp, OrbitalType);
	const char * bw = orbset->getAttributeValue(CML_convert(MMP_WavefunctionType));
	if (bw) ConvertTypeOfWavefunction(bw, BaseWavefunction);
	const char * symmetries = nullptr; //label lists, parsed once the vectors are known
	const char * betaSymmetries = nullptr;
	XMLElementList children = orbset->getChildren();
	{
			//grab the attributes first which are required to dimension the arrays
		orbset->getAttributeValue(CML_convert(MMP_NumAlphaOrbs), NumAlphaOrbs);
		orbset->getAttributeValue(CML_convert(MMP_NumBetaOrbs), NumBetaOrbs);
		orbset->getAttributeValue(CML_convert(MMP_NumOccAlphaOrbs), NumOccupiedAlphaOrbs);
		orbset->getAttributeValue(CML_convert(MMP_NumOccBetaOrbs), NumOccupiedBetaOrbs);
		orbset->getAttributeValue(CML_convert(MMP_NumBasisFunctions), NumBasisFunctions);
		orbset->getAttributeValue(CML_convert(MMP_StartingOrbOffset), StartingOffset);
		for (int i=0; i<children.length(); i++) {
			XMLElement * child = children.item(i);
			CML_Element childtype;
			if (!strcasecmp(child->getName(), CML_convert(MMP_OrbitalLabel))) {
				setLabel(child->getValue());
			} else if (CML_convert(child->getName(), childtype)) {
				const char * title = child->getAttributeValue(CML_convert(titleAttr));
				if (title) {	//This can be for the Arrays and matrix
					MMP_OrbitalSetNS titlename;
					if (CML_convert(title, titlename)) {
						switch (titlename) {
							case MMP_OrbVectors:
							{
								long na, nb;
								if (child->getAttributeValue(CML_convert(columnsAttr), na)) {
									if (child->getAttributeValue(CML_convert(rowsAttr), nb)) {
										if ((na == NumAlphaOrbs) && (nb == NumBasisFunctions) &&
											CountFitsText(*child, na, nb)) {
											Vectors.assign(NumAlphaOrbs*NumBasisFunctions, 0.0f);
											long test = child->getFloatArray(na*nb, DataOrNull(Vectors));
											if (test != na*nb) {
												Vectors = {};
											}
										}
									}
								}
							}
								break;
							case MMP_BetaOrbVectors:
							{
								long nb, nbf;
								if (child->getAttributeValue(CML_convert(columnsAttr), nb)) {
									if (child->getAttributeValue(CML_convert(rowsAttr), nbf)) {
										if ((nb == NumBetaOrbs) && (nbf == NumBasisFunctions) &&
											CountFitsText(*child, nb, nbf)) {
											VectorsB.assign(NumBetaOrbs*NumBasisFunctions, 0.0f);
											long test = child->getFloatArray(nb*nbf, DataOrNull(VectorsB));
											if (test != nb*nbf) {
												VectorsB = {};
											}
										}
									}
								}
							}
								break;
							case MMP_OrbEnergies:
							{
								long na;
								if (child->getAttributeValue(CML_convert(sizeAttr), na)) {
									if (na == NumAlphaOrbs && CountFitsText(*child, na)) {
										Energy.assign(NumAlphaOrbs, 0.0f);
										long test = child->getFloatArray(na, DataOrNull(Energy));
										if (test != na) {
											Energy = {};
										}
									}
								}
							}
								break;
							case MMP_BetaOrbEnergies:
							{
								long nb;
								if (child->getAttributeValue(CML_convert(sizeAttr), nb)) {
									if (nb == NumBetaOrbs && CountFitsText(*child, nb)) {
										EnergyB.assign(NumBetaOrbs, 0.0f);
										long test = child->getFloatArray(nb, DataOrNull(EnergyB));
										if (test != nb) {
											EnergyB = {};
										}
									}
								}
							}
								break;
							case MMP_OrbOccupations:
							{
								long na;
								if (child->getAttributeValue(CML_convert(sizeAttr), na)) {
									if (na == NumAlphaOrbs && CountFitsText(*child, na)) {
										OrbOccupation.assign(NumAlphaOrbs, 0.0f);
										long test = child->getFloatArray(na, DataOrNull(OrbOccupation));
										if (test != na) {
											OrbOccupation = {};
										}
									}
								}
							}
								break;
							case MMP_BetaOrbOccupations:
							{
								long nb;
								if (child->getAttributeValue(CML_convert(sizeAttr), nb)) {
									if (nb == NumBetaOrbs && CountFitsText(*child, nb)) {
										OrbOccupationB.assign(NumBetaOrbs, 0.0f);
										long test = child->getFloatArray(nb, DataOrNull(OrbOccupationB));
										if (test != nb) {
											OrbOccupationB = {};
										}
									}
								}
							}
								break;
							case MMP_OrbSyms:
							{
								long temp;
								if (child->getAttributeValue(CML_convert(sizeAttr), temp)) {
									if (temp == NumAlphaOrbs) symmetries = child->getValue();
								}
							}
								break;
							case MMP_BetaOrbSyms:
							{
								long temp;
								if (child->getAttributeValue(CML_convert(sizeAttr), temp)) {
									if (temp == NumBetaOrbs) betaSymmetries = child->getValue();
								}
							}
								break;
							default:
							{
								LogMessage("Unknown CML element in OrbitalRec::ReadXML: %s", child->getName());
							}
								break;
						}
					}
				}
			}
		}
	}
	//A label list may be shorter than its count, so the list cannot bound the count; the number of
	//coefficients read does.
	const long coefficients = static_cast<long>(Vectors.size());
	if (symmetries && NumAlphaOrbs <= coefficients)
		ParseSymmetryLabels(symmetries, NumAlphaOrbs, SymType);
	if (betaSymmetries && NumBetaOrbs <= coefficients)
		ParseSymmetryLabels(betaSymmetries, NumBetaOrbs, SymTypeB);
	if (!Vectors.empty()) result = true;	//Probably should do some thing more...
	return result;
}
bool AnnotationMarker::ReadXML(XMLElement * Annotation) {
	bool result = Annotation->getAttributeValue(kAnnAtom1XML, atoms[0]);

	return result;
}
bool AnnotationLength::ReadXML(XMLElement * Annotation) {
	bool result = Annotation->getAttributeValue(kAnnAtom1XML, atoms[0]);
	result = result && Annotation->getAttributeValue(kAnnAtom2XML, atoms[1]);

	return result;
}

bool AnnotationAngle::ReadXML(XMLElement * Annotation) {

	bool result = Annotation->getAttributeValue(kAnnAtom1XML, atoms[0]);
	result = result && Annotation->getAttributeValue(kAnnAtom2XML, atoms[1]);
	result = result && Annotation->getAttributeValue(kAnnAtom3XML, atoms[2]);
	
	return result;
}
bool AnnotationDihedral::ReadXML(XMLElement * Annotation) {
	bool result = Annotation->getAttributeValue(kAnnAtom1XML, atoms[0]);
	result = result && Annotation->getAttributeValue(kAnnAtom2XML, atoms[1]);
	result = result && Annotation->getAttributeValue(kAnnAtom3XML, atoms[2]);
	result = result && Annotation->getAttributeValue(kAnnAtom4XML, atoms[3]);
	
	return result;
}


