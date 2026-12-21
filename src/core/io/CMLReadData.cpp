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
#if defined(WIN32)
#undef AddAtom
#endif

void Internals::ReadXML(XMLElement * parent) {
	XMLElementList * children = parent->getChildren();
	if (children) {
		for (int i=0; i<children->length(); i++) {
			XMLElement * child = children->item(i);
			const char * name = child->getName();
			if (!strcmp(name, CML_convert(MMP_MOPacStyleInternals))) {
				if (!MOPacStyle) {
					MOPacStyle = new MOPacInternals(child);
				}
			}
		}
		delete children;
	}
}
MOPacInternals::MOPacInternals(XMLElement * parent) {
	ConnectionAtoms = NULL;
	Values = NULL;
	Type = NULL;
	Allocation = Count = 0;
	if (parent->getAttributeValue(CML_convert(MMP_MOPacStyleCount), Count)) {
		ConnectionAtoms = new long[Count];
		Values = new float[Count];
		Type = new char[Count];
		if (!ConnectionAtoms || !Values || !Type) throw MemoryError();
		Allocation = Count;
		XMLElementList * children = parent->getChildren();
		if (children) {
			for (int i=0; i<children->length(); i++) {
				XMLElement * child = children->item(i);
				const char * title = child->getAttributeValue(CML_convert(titleAttr));
				MMP_InternalCoordNS attr;
				if (CML_convert(title, attr)) {
					const char * val = child->getValue();
					int nchar=0, pos=0;
					switch (attr) {
						case MMP_MOPacStyleConnections:
						{
							for (int j=0; j<Count; j++) {
								sscanf(&(val[pos]), "%ld%n", &(ConnectionAtoms[j]), &nchar);
								pos += nchar;
							}
						}
							break;
						case MMP_MOPacStyleValues:
						{
							for (int j=0; j<Count; j++) {
								sscanf(&(val[pos]), "%f%n", &(Values[j]), &nchar);
								pos += nchar;
							}
						}
							break;
						case MMP_MOPacStyleTypes:
						{
							for (int j=0; j<Count; j++) {
								int temp;
								sscanf(&(val[pos]), "%d%n", &temp, &nchar);
								Type[j] = temp;
								pos += nchar;
							}
						}
							break;
						default:
						{
							LogMessage("Unknown CML element in MOPacInternals::MOPacInternals: %s", child->getName());
						}
							break;
					}
				}
			}
			delete children;
		}
	}
}

BasisSet * BasisSet::ReadXML(XMLElement * parent) {
	long mlength=0, nshells=0, nfuncs=0, shellCount=0;
	BasisSet * target = NULL;
	XMLElement * BSXML = parent->getFirstChild();
	if (BSXML) {
		if (!strcmp(BSXML->getName(), CML_convert(MMP_BasisSetElement))) {
			BSXML->getAttributeValue(CML_convert(MMP_BSMapLength), mlength);
			BSXML->getAttributeValue(CML_convert(MMP_BSNumShells), nshells);
			BSXML->getAttributeValue(CML_convert(MMP_BSNumFunctions), nfuncs);
			try {
				if ((mlength>0)&&(nshells>0)) {
					target = new BasisSet(mlength, nshells);
					target->NumFuncs = nfuncs;
					target->NumShells = nshells;
					target->MapLength = mlength;
					XMLElementList * children = BSXML->getChildren();
					if (children) {
						for (int i=0; i<children->length(); i++) {
							XMLElement * child = children->item(i);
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
						delete children;
					}
				}
			}
			catch (DataError error) {
				if (target) {
					delete target;
					target = NULL;
				}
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
		if (temp <= 0) throw DataError();
		NumPrims = temp;
		XMLElementList * children = parent->getChildren();
		if (children) {
			for (int i=0; i<children->length(); i++) {
				XMLElement * child = children->item(i);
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
										if (sscanf(&(val[pos]), "%f%n", &tempexp, &nchar) != 1) throw DataError();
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
										if (sscanf(&(val[pos]), "%f%n", &tempcoef, &nchar) != 1) throw DataError();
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
										if (sscanf(&(val[pos]), "%f%n", &tempcoef, &nchar) != 1) throw DataError();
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
			delete children;
		}
	} else throw DataError();
}
void GradientData::ReadXML(XMLElement * grad) {
	XMLElementList * children = grad->getChildren();
	if (children) {
		for (int i=0; i<children->length(); i++) {
			XMLElement * child = children->item(i);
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
												if (rows > 0) {
													delete [] CartesianGradient;
													CartesianGradient = new CPoint3D[rows];
													CartAllocation = rows;
													int pos = 0, nchar;
													const char * value = child->getValue();
													for (int j=0; j<rows; j++) {
														int count = sscanf(&(value[pos]), "%f %f %f%n",
																		   &(CartesianGradient[j].x),
																		   &(CartesianGradient[j].y),
																		   &(CartesianGradient[j].z), &nchar);
														pos += nchar;
														if (count != 3) {
															delete [] CartesianGradient;
															CartesianGradient = NULL;
															CartAllocation = 0;
															break;
														}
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
		delete children;
	}
}
void VibRec::ReadXML(XMLElement * vibs, const long & NumAtoms) {
	XMLElementList * children = vibs->getChildren();
	if (children) {
		//Files written before the attribute became a valid XML name call it "Number Modes".
		if (vibs->getAttributeValue(CML_convert(MMP_NormalModesCount), NumModes) ||
				vibs->getAttributeValue("Number Modes", NumModes)) {
			for (int i=0; i<children->length(); i++) {
				XMLElement * child = children->item(i);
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
														if (value && (NumAtoms > 0) && (NumModes == (rows/NumAtoms))) {
															NormMode.reserve(rows);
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
													Frequencies.reserve(NumModes);
													int mode=0;
													std::ostringstream buf;
													for (int j=0; j<len; j++) {
														if (v[j] != '|') {
															buf << v[j];
														} else {
															Frequencies.push_back(buf.str());
															mode ++;
															buf.str("");
														}
													}
													if (!buf.str().empty()) {
														Frequencies.push_back(buf.str());
														mode ++;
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
													Symmetry.reserve(NumModes);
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
													Intensities.reserve(NumModes);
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
													ReducedMass.reserve(NumModes);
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
													RamanIntensity.reserve(NumModes);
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
													Depolarization.reserve(NumModes);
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
		delete children;
	}
}
bool OrbitalRec::ReadXML(XMLElement * orbset) {
	bool result = false;	//return true only if we get a good, complete element
	const char * otyp = orbset->getAttributeValue(CML_convert(MMP_OrbitalTypeAttr));
	if (otyp) ConvertTypeOfOrbital(otyp, OrbitalType);
	const char * bw = orbset->getAttributeValue(CML_convert(MMP_WavefunctionType));
	if (bw) ConvertTypeOfWavefunction(bw, BaseWavefunction);
	XMLElementList * children = orbset->getChildren();
	if (children) {
			//grab the attributes first which are required to dimension the arrays
		orbset->getAttributeValue(CML_convert(MMP_NumAlphaOrbs), NumAlphaOrbs);
		orbset->getAttributeValue(CML_convert(MMP_NumBetaOrbs), NumBetaOrbs);
		orbset->getAttributeValue(CML_convert(MMP_NumOccAlphaOrbs), NumOccupiedAlphaOrbs);
		orbset->getAttributeValue(CML_convert(MMP_NumOccBetaOrbs), NumOccupiedBetaOrbs);
		orbset->getAttributeValue(CML_convert(MMP_NumBasisFunctions), NumBasisFunctions);
		orbset->getAttributeValue(CML_convert(MMP_StartingOrbOffset), StartingOffset);
		for (int i=0; i<children->length(); i++) {
			XMLElement * child = children->item(i);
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
										if ((na == NumAlphaOrbs)&&(nb == NumBasisFunctions)) {
											if (Vectors) {
												delete [] Vectors;
												Vectors = NULL;
											}
											Vectors = new float[NumAlphaOrbs*NumBasisFunctions];
											long test = child->getFloatArray(na*nb, Vectors);
											if (test != na*nb) {
												delete [] Vectors;
												Vectors = NULL;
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
										if ((nb == NumBetaOrbs)&&(nbf == NumBasisFunctions)) {
											if (VectorsB) {
												delete [] VectorsB;
												VectorsB = NULL;
											}
											VectorsB = new float[NumBetaOrbs*NumBasisFunctions];
											long test = child->getFloatArray(nb*nbf, VectorsB);
											if (test != nb*nbf) {
												delete [] VectorsB;
												VectorsB = NULL;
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
									if (na == NumAlphaOrbs) {
										if (Energy) {
											delete [] Energy;
											Energy = NULL;
										}
										Energy = new float[NumAlphaOrbs];
										long test = child->getFloatArray(na, Energy);
										if (test != na) {
											delete [] Energy;
											Energy = NULL;
										}
									}
								}
							}
								break;
							case MMP_BetaOrbEnergies:
							{
								long nb;
								if (child->getAttributeValue(CML_convert(sizeAttr), nb)) {
									if (nb == NumBetaOrbs) {
										if (EnergyB) {
											delete [] EnergyB;
											EnergyB = NULL;
										}
										EnergyB = new float[NumBetaOrbs];
										long test = child->getFloatArray(nb, EnergyB);
										if (test != nb) {
											delete [] EnergyB;
											EnergyB = NULL;
										}
									}
								}
							}
								break;
							case MMP_OrbOccupations:
							{
								long na;
								if (child->getAttributeValue(CML_convert(sizeAttr), na)) {
									if (na == NumAlphaOrbs) {
										if (OrbOccupation) {
											delete [] OrbOccupation;
											OrbOccupation = NULL;
										}
										OrbOccupation = new float[NumAlphaOrbs];
										long test = child->getFloatArray(na, OrbOccupation);
										if (test != na) {
											delete [] OrbOccupation;
											OrbOccupation = NULL;
										}
									}
								}
							}
								break;
							case MMP_BetaOrbOccupations:
							{
								long nb;
								if (child->getAttributeValue(CML_convert(sizeAttr), nb)) {
									if (nb == NumBetaOrbs) {
										if (OrbOccupationB) {
											delete [] OrbOccupationB;
											OrbOccupationB = NULL;
										}
										OrbOccupationB = new float[NumBetaOrbs];
										long test = child->getFloatArray(nb, OrbOccupationB);
										if (test != nb) {
											delete [] OrbOccupationB;
											OrbOccupationB = NULL;
										}
									}
								}
							}
								break;
							case MMP_OrbSyms:
							{
								long temp;
								if (child->getAttributeValue(CML_convert(sizeAttr), temp)) {
									if (temp == NumAlphaOrbs) {
										const char * sym = child->getValue();
										if (sym) {
											if (SymType) {
												delete [] SymType;
												SymType = NULL;
											}
											size_t len = strlen(sym);
											SymType = new char[5*NumAlphaOrbs];
											long pos = 0;
											for (long ialpha=0; ialpha<NumAlphaOrbs; ialpha++) {
												int n=0;
												while (sym[pos] != ' ') {
													SymType[n+5*ialpha] = sym[pos];
													pos++;
													n++;
													if (pos >= len) {
														ialpha = NumAlphaOrbs;
														break;
													}
												}
												SymType[n+5*ialpha] = '\0';
												while (sym[pos]==' ') pos++;
											}
										}
									}
								}
							}
								break;
							case MMP_BetaOrbSyms:
							{
								long temp;
								if (child->getAttributeValue(CML_convert(sizeAttr), temp)) {
									if (temp == NumBetaOrbs) {
										const char * sym = child->getValue();
										if (sym) {
											if (SymTypeB) {
												delete [] SymTypeB;
												SymTypeB = NULL;
											}
											size_t len = strlen(sym);
											SymTypeB = new char[5*NumBetaOrbs];
											long pos = 0;
											for (long ii=0; ii<NumBetaOrbs; ii++) {
												int n=0;
												while (sym[pos] != ' ') {
													SymTypeB[n+5*ii] = sym[pos];
													pos++;
													n++;
													if (pos >= len) {
														ii = NumBetaOrbs;
														break;
													}
												}
												SymTypeB[n+5*ii] = '\0';
												while (sym[pos]==' ') pos++;
											}
										}
									}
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
		delete children;
	}
	if (Vectors!= NULL) result = true;	//Probably should do some thing more...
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


