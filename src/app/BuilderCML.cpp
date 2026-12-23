/*
 *  (c) 2004 Iowa State University
 *      see the LICENSE file in the top level directory
 */

/* CML reading and writing of the builder's structure library
   (StructureGroup, Structure). Split from CML.cpp, which is part of the
   core library; the builder is part of the app.
*/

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
#include <memory>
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
#include "build_palette.h"
#include "Log.h"

long StructureGroup::WriteCMLFile(void) const {

	FILE * save_file = fopen(filename.mb_str(wxConvUTF8), "wb");
	if (save_file == NULL) {
		MessageAlert("Unable to access the file.");
		return 0;
	}
	
	BufferFile * Buffer = new BufferFile(save_file, true);

	XMLDocument xDoc(CML_convert(CMLElement), "CML uri");
	XMLElement * xmlRoot = xDoc.getDocumentRoot();
	xmlRoot->addAttribute("xmlns", "http://www.xml-cml.org/schema/schema24/schema.xsd");

	XMLElement *MetaDataListXML = xmlRoot->addChildElement(CML_convert(MetaDataListElement));
	XMLElement *el = MetaDataListXML->addChildElement(CML_convert(MetaDataElement));
	el->addAttribute(CML_convert(nameAttr), CML_convert(MMP_Structures));

	std::vector<Structure *>::const_iterator struc;
	for (struc = structures.begin(); struc != structures.end(); ++struc) {
		(*struc)->WriteXML(el);
	}

	std::ostringstream CMLtext;
	CMLtext << xDoc;
	Buffer->Write(CMLtext.str().c_str(), CMLtext.str().length()); 

	if (Buffer) {
		delete Buffer;
	}
	fclose(save_file);
	return CMLtext.str().length();
}

long StructureGroup::ReadCMLFile(void) {

	// Open file of new structures.  If the file couldn't be opened, we
	// don't do anything.  (There used to be an error message here, but
	// there's a strong chance that the file might not exist, which is
	// a perfectly legal thing.)
	// Declared before Buffer, which reads from it, so that it is closed last.
	const auto closeFile = [](FILE * f) { fclose(f); };
	std::unique_ptr<FILE, decltype(closeFile)> load_file(fopen(filename.mb_str(wxConvUTF8), "rb"),
														 closeFile);
	if (!load_file) {
		return false;
	}

	std::unique_ptr<BufferFile> Buffer;
	try {
		Buffer = std::make_unique<BufferFile>(load_file.get(), false);
	} catch (const std::bad_alloc &) {
		MessageAlert("Insufficient memory to read in the file.");
	} catch (const MemoryError &) {
		MessageAlert("Insufficient memory to read in the file.");
	} catch (const DataError &) {
		MessageAlert("Invalid data encountered while reading the file.");
	} catch (const FileError &) {
		MessageAlert("File System error, read aborted.");
	}
	if (!Buffer) return 1; // the user has been told why

	short errors = 0;
	long fsize = Buffer->GetFileSize();

	if (!fsize) {
		return 0;
	}
	auto xmlbuffer = std::make_unique<char[]>(fsize + 1);

	Buffer->SetFilePos(0);
	Buffer->Read(xmlbuffer.get(), fsize);
	try {
		XMLDocument xDoc(std::move(xmlbuffer), fsize);
		if (xDoc.parse()) {
			XMLElement * root = xDoc.getDocumentRoot();
			CML_Element rootname;
			if (CML_convert(root->getName(), rootname)) {

				if (rootname != CMLElement) {
					throw DataError();
				}

				XMLElement *child = root->getFirstChild();
				// A root without elements is a library without structures.
				if (child == NULL) return 0;
				CML_Element elName;
				if (!CML_convert(child->getName(), elName) || elName != MetaDataListElement) {
					throw DataError();
				}

				XMLElement * mdchild = child->getFirstChild();
				if (mdchild != NULL) {
					const char *name = mdchild->getAttributeValue(CML_convert(nameAttr));
					if (name) {
						MMP_MetadataNamespace attr;
						if (!CML_convert(name, attr) || attr != MMP_Structures) {
							throw DataError();
						}

						XMLElement *struc_el = mdchild->getFirstChild();
						while (struc_el) {
							if (struc_el->isName(kStructureXML)) {
								// The group owns what is in structures.
								auto struc = std::make_unique<Structure>();
								if (struc->ReadXML(struc_el)) {
									structures.push_back(struc.get());
									struc.release();
								}
							}
							struc_el = struc_el->getNextChild();
						}
					}
				}

			} else {
				MessageAlert("Unable to parse XML.");
				errors++;
			}
		} else {
			errors++;
			MessageAlert("An error occurred in parsing the structures file.");
		}
	} catch (...) {
		MMP_LOG_CAUGHT("Reading the structures file");
		MessageAlert("XML Exception");
		errors++;
	}

	return errors;

}

void Structure::WriteXML(XMLElement *parent) const {

	int i;
	char line[kMaxLineLength];

	XMLElement *struc_el = parent->addChildElement(kStructureXML);

	struc_el->addAttribute(CML_convert(nameAttr),
						   std::string(name.ToAscii()).c_str());
	
	if (FragName.size() > 0) {
		struc_el->addAttribute(kFRAGNAMEXML, FragName.c_str());
	}

	if (frag_def.size()) {
		struc_el->addChildElement("FragmentDefinition", frag_def.c_str());
	}

	XMLElement *atoms_el = struc_el->addChildElement("atoms");
	atoms_el->addAttribute(CML_convert(sizeAttr), GetNumAtoms());

	// Export all atoms.
	XMLElement *atom_el;
	for (i = 0; i < GetNumAtoms(); i++) {
		atom_el = atoms_el->addChildElement("atom");

		snprintf(line, kMaxLineLength, "a%d", i);
		atom_el->addAttribute(CML_convert(IdAttr), line);

		atom_el->addAttribute(CML_convert(elementTypeAttr),
							  CML_TypetoName(atoms[i].GetType()));

		snprintf(line, kMaxLineLength, "%f", atoms[i].Position.x);
		atom_el->addAttribute(CML_convert(X3Attr), line);
		snprintf(line, kMaxLineLength, "%f", atoms[i].Position.y);
		atom_el->addAttribute(CML_convert(Y3Attr), line);
		snprintf(line, kMaxLineLength, "%f", atoms[i].Position.z);
		atom_el->addAttribute(CML_convert(Z3Attr), line);

		snprintf(line, kMaxLineLength, "%d", atoms[i].coordinationNumber);
		atom_el->addAttribute(CML_convert(coordinationNumberAttr), line);

		snprintf(line, kMaxLineLength, "%d", atoms[i].LPCount);
		atom_el->addAttribute(CML_convert(lonePairCountAttr), line);
	}

	// Export all bonds.
	XMLElement *bonds_el = struc_el->addChildElement("bonds");
	bonds_el->addAttribute(CML_convert(sizeAttr), GetNumBonds());

	XMLElement *bond_el;
	for (i = 0; i < GetNumBonds(); i++) {
		bond_el = bonds_el->addChildElement("bond");

		snprintf(line, kMaxLineLength, "b%d", i);
		bond_el->addAttribute(CML_convert(IdAttr), line);

		snprintf(line, kMaxLineLength, "a%ld a%ld", bonds[i].Atom1,
				 bonds[i].Atom2);
		bond_el->addAttribute(CML_convert(atomRefs2Attr), line);
		bond_el->addAttribute(CML_convert(orderAttr),
							  CML_convert(bonds[i].Order));
	}
}

bool Structure::ReadXML(XMLElement *struc_el) {

	const char *attr;
	XMLElement *el;
	XMLElement *atom_el;
	XMLElement *bond_el;
	int i;

	// First we get structure's name.
	attr = struc_el->getAttributeValue(CML_convert(nameAttr));
	if (!attr) return false;

	name = wxString(attr, wxConvUTF8);

	attr = struc_el->getAttributeValue(kFRAGNAMEXML);
	if (attr != NULL) {
		FragName = std::string(attr);
	}

	el = struc_el->getFirstChild();
	if (!el) return false;

	// See if fragment definition exists.
	if (strcmp(el->getName(), "FragmentDefinition") == 0) {
		// <FragmentDefinition/> has no text: the structure has no definition.
		if (const char * text = el->getValue()) frag_def = text;
		el = el->getNextChild();
		if (!el) return false;
	}

	// The declared counts size the arrays, so they must match the elements
	// that are really there: a count larger than the children would leave
	// default atoms or bonds behind (and ask for memory the file does not
	// back), a smaller one would drop data.
	auto countChildren = [](const XMLElement *parent) {
		long n = 0;
		for (const XMLElement *c = parent->getFirstChild(); c; c = c->getNextChild()) ++n;
		return n;
	};

	// Then we get an atoms element which contains some number of
	// atom elements.

	attr = el->getAttributeValue(CML_convert(sizeAttr));
	if (!attr) return false;
	long natoms = 0;
	if (sscanf(attr, "%ld", &natoms) != 1 || natoms < 0) return false;
	if (natoms != countChildren(el)) return false;
	if (!natoms) return true;

	atoms.assign(natoms, mpAtom());

	i = 0;
	atom_el = el->getFirstChild();

	while (atom_el) {
		if (i >= natoms) {
			MMP_LOG_ERROR("Malformed structure: more atom elements than the declared %ld", natoms);
			return false;
		}

		attr = atom_el->getAttributeValue(CML_convert(elementTypeAttr));
		if (!attr) return false;

		atoms[i].Type = ::SetAtomType((const unsigned char *) attr);
		if (atoms[i].Type <= 0) return false;

		attr = atom_el->getAttributeValue(CML_convert(X3Attr));
		if (!attr) return false;
		if (sscanf(attr, "%f", &atoms[i].Position.x) != 1) return false;

		attr = atom_el->getAttributeValue(CML_convert(Y3Attr));
		if (!attr) return false;
		if (sscanf(attr, "%f", &atoms[i].Position.y) != 1) return false;

		attr = atom_el->getAttributeValue(CML_convert(Z3Attr));
		if (!attr) return false;
		if (sscanf(attr, "%f", &atoms[i].Position.z) != 1) return false;

		attr = atom_el->getAttributeValue(CML_convert(coordinationNumberAttr));
		if (!attr) return false;
		if (sscanf(attr, "%hd", &atoms[i].coordinationNumber) != 1) return false;

		attr = atom_el->getAttributeValue(CML_convert(lonePairCountAttr));
		if (!attr) return false;
		if (sscanf(attr, "%hd", &atoms[i].LPCount) != 1) return false;

		atom_el = atom_el->getNextChild();
		i++;
	}

	// Then we get a bonds element which contains some number of
	// bond elements.
	el = el->getNextChild();
	if (!el) return false;

	attr = el->getAttributeValue(CML_convert(sizeAttr));
	if (!attr) return false;
	long nbonds = 0;
	if (sscanf(attr, "%ld", &nbonds) != 1 || nbonds < 0) return false;
	if (nbonds != countChildren(el)) return false;

	// Nothing else to do if there aren't any bonds.
	if (!nbonds) return true;

	bonds.assign(nbonds, Bond());
	i = 0;
	bond_el = el->getFirstChild();
	while (bond_el) {
		if (i >= nbonds) {
			MMP_LOG_ERROR("Malformed structure: more bond elements than the declared %ld", nbonds);
			return false;
		}

		attr = bond_el->getAttributeValue(CML_convert(atomRefs2Attr));
		if (!attr) return false;
		if (sscanf(attr, "a%ld a%ld", &bonds[i].Atom1, &bonds[i].Atom2) != 2) return false;
		// The builder indexes the atoms with these.
		if (bonds[i].Atom1 < 0 || bonds[i].Atom1 >= natoms ||
			bonds[i].Atom2 < 0 || bonds[i].Atom2 >= natoms ||
			bonds[i].Atom1 == bonds[i].Atom2) return false;

		attr = bond_el->getAttributeValue(CML_convert(orderAttr));
		if (!attr) return false;
		CML_convert(attr, bonds[i].Order);

		bond_el = bond_el->getNextChild();
		i++;
	}

	return true;
}
