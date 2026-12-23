/*
 * Structure::ReadXML (the builder's structure library, src/app/BuilderCML.cpp):
 * the element counts in the file must match the elements that are there, and
 * every bond must name atoms of the structure. Built from BuilderCML.cpp with
 * stubs for the two Structure members that live in the builder dialog code,
 * so it needs wxWidgets (wxString) but no display. Run under AddressSanitizer.
 * Writes a temporary file into the working directory.
 *
 * Usage: app_structure_xml_test <source directory>
 */

#include "Globals.h"
#include "build_palette.h"
#include "XML.hpp"

#include <algorithm>
#include <cstdio>
#include <fstream>
#include <iterator>
#include <memory>
#include <string>
#include <vector>

// Defined in build_palette.cpp with the dialog; not needed to read a structure.
Structure::Structure() : atom_to_prune(-1), link_atom(-1), link_site(0) {}
void Structure::SetPruneAtom(long) {}
StructureGroup::StructureGroup(const wxString & fn, bool custom)
	: filename(fn), is_custom(custom) {}
StructureGroup::~StructureGroup(void) {
	for (Structure * s : structures) delete s;
}

static int gFailures = 0;

static void Check(bool ok, const std::string & what) {
	std::printf("%s: %s\n", ok ? "ok  " : "FAIL", what.c_str());
	std::fflush(stdout);
	if (!ok) gFailures++;
}

static std::string AtomXML(int id) {
	return "<atom id=\"a" + std::to_string(id) + "\" elementType=\"C\" x3=\"0.0\" y3=\"0.0\" z3=\"" +
		   std::to_string(id) + ".0\" coordinationNumber=\"4\" lonePairCount=\"0\"></atom>\n";
}

/// A structure of two atoms and one bond, with the given pieces replaced.
static std::string StructureXML(const std::string & fragment = "", const std::string & natoms = "2",
								const std::string & nbonds = "1", const std::string & refs = "a0 a1") {
	return "<Structure name=\"test\">\n" + fragment + "<atoms size=\"" + natoms + "\">\n" + AtomXML(0) + AtomXML(1) +
		   "</atoms>\n<bonds size=\"" + nbonds + "\">\n<bond id=\"b0\" atomRefs2=\"" + refs +
		   "\" order=\"S\"></bond>\n</bonds>\n</Structure>\n";
}

/// Parses the text (a list of Structure elements) and runs ReadXML on each.
/// Returns the structures that read.
static std::vector<std::unique_ptr<Structure>> ReadAll(const std::string & structures, int * attempted = NULL) {
	const std::string text = "<?xml version=\"1.0\" encoding=\"UTF-8\" ?>\n<cml>\n<metadataList>\n"
							 "<metadata name=\"Structures\">\n" + structures + "</metadata>\n</metadataList>\n</cml>\n";
	std::vector<std::unique_ptr<Structure>> result;
	int count = 0;
	// The parser keeps the buffer, so it holds exactly the text.
	auto buffer = std::make_unique<char[]>(text.size() + 1);
	std::copy(text.begin(), text.end(), buffer.get());
	buffer[text.size()] = '\0';
	{
		XMLDocument doc(std::move(buffer), static_cast<long>(text.size()));
		if (doc.parse()) {
			XMLElement * list = doc.getDocumentRoot()->getFirstChild();
			XMLElement * meta = list ? list->getFirstChild() : NULL;
			for (XMLElement * el = meta ? meta->getFirstChild() : NULL; el; el = el->getNextChild()) {
				if (!el->isName("Structure")) continue;
				++count;
				std::unique_ptr<Structure> s(new Structure);
				if (s->ReadXML(el)) result.push_back(std::move(s));
			}
		}
	}
	if (attempted) *attempted = count;
	return result;
}

static bool Reads(const std::string & xml) { return ReadAll(xml).size() == 1; }

static void CheckSynthetic() {
	auto good = ReadAll(StructureXML());
	Check(good.size() == 1 && good[0]->GetNumAtoms() == 2 && good[0]->GetNumBonds() == 1 &&
			  good[0]->bonds[0].Atom1 == 0 && good[0]->bonds[0].Atom2 == 1,
		  "a well formed structure reads");
	Check(Reads(StructureXML("<FragmentDefinition>x</FragmentDefinition>\n")), "a structure with a fragment definition reads");
	auto selfClosed = ReadAll(StructureXML("<FragmentDefinition/>\n"));
	Check(selfClosed.size() == 1 && selfClosed[0]->GetNumAtoms() == 2 && selfClosed[0]->frag_def.empty(),
		  "a structure with an empty fragment definition element reads");

	Check(!Reads(StructureXML("", "3")), "more atoms declared than present is refused");
	Check(!Reads(StructureXML("", "1")), "fewer atoms declared than present is refused");
	Check(!Reads(StructureXML("", "1000000000")), "a huge atom count is refused without allocating it");
	Check(!Reads(StructureXML("", "-1")), "a negative atom count is refused");
	Check(!Reads(StructureXML("", "two")), "an unreadable atom count is refused");
	Check(!Reads(StructureXML("", "2", "4")), "more bonds declared than present is refused");
	Check(!Reads(StructureXML("", "2", "0")), "fewer bonds declared than present is refused");
	Check(!Reads(StructureXML("", "2", "1000000000")), "a huge bond count is refused without allocating it");
	Check(!Reads(StructureXML("", "2", "1", "a0 a7")), "a bond to an atom that does not exist is refused");
	Check(!Reads(StructureXML("", "2", "1", "a-1 a1")), "a bond to a negative atom is refused");
	Check(!Reads(StructureXML("", "2", "1", "a0 a0")), "a bond from an atom to itself is refused");
	Check(!Reads(StructureXML("", "2", "1", "a0")), "a bond with one atom is refused");

	// Only a name and a fragment definition: the atoms element is missing.
	Check(!Reads("<Structure name=\"t\">\n<FragmentDefinition>x</FragmentDefinition>\n</Structure>\n"),
		  "a structure that ends after its fragment definition is refused");
	Check(Reads("<Structure name=\"t\">\n<atoms size=\"0\"></atoms>\n</Structure>\n"),
		  "a structure without atoms reads");
	Check(!Reads("<Structure name=\"t\">\n<atoms size=\"1\">\n" + AtomXML(0) + "</atoms>\n</Structure>\n"),
		  "a structure without a bonds element is refused");

	// A bad structure does not stop the next one from reading.
	int attempted = 0;
	auto mixed = ReadAll(StructureXML("", "9") + StructureXML(), &attempted);
	Check(attempted == 2 && mixed.size() == 1, "the structure after a refused one reads");
}

/// The structure libraries the program ships must still read in full.
static void CheckShipped(const std::string & src) {
	const char * files[] = {"organics.cml", "solvents.cml", "amino_acids.cml"};
	const int expected[] = {11, 10, 20};
	for (int i = 0; i < 3; i++) {
		std::ifstream in(src + "/resources/" + files[i], std::ios::binary);
		std::string text((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
		// ReadAll wraps the structures itself: keep what is inside <metadata>.
		const size_t from = text.find("<Structure ");
		const size_t to = text.rfind("</metadata>");
		int attempted = 0;
		auto read = from == std::string::npos || to == std::string::npos
						? std::vector<std::unique_ptr<Structure>>()
						: ReadAll(text.substr(from, to - from), &attempted);
		std::printf("      %s: %d of %d structures read\n", files[i], (int) read.size(), attempted);
		Check(attempted == expected[i] && (int) read.size() == expected[i], std::string(files[i]) + " reads in full");
	}
}

/// Reading a structure library file: a missing one is fine, an empty one is an
/// error that must not crash, one without structures and a shipped one read.
static void CheckFiles(const std::string & src) {
	StructureGroup missing(wxString::FromUTF8("structure_xml_test_missing.cml"), true);
	Check(missing.ReadCMLFile() == 0 && missing.structures.empty(),
		  "a missing library file is not an error");

	const char * emptyName = "structure_xml_test_empty.cml";
	std::ofstream(emptyName, std::ios::binary).close();
	StructureGroup empty(wxString::FromUTF8(emptyName), true);
	Check(empty.ReadCMLFile() != 0 && empty.structures.empty(), "an empty library file is refused");
	std::remove(emptyName);

	// A library with no structures at all: a root element without children.
	const char * noneName = "structure_xml_test_none.cml";
	for (const char * text : {"<cml></cml>\n", "<cml/>\n", "<cml>\n<metadataList></metadataList>\n</cml>\n"}) {
		std::ofstream(noneName, std::ios::binary) << text;
		StructureGroup none(wxString::FromUTF8(noneName), true);
		Check(none.ReadCMLFile() == 0 && none.structures.empty(),
			  std::string("a library without structures reads: ") + text);
	}
	std::remove(noneName);

	// A first element or a metadata name that is not known is refused.
	for (const char * text :
		 {"<cml><bogus></bogus></cml>\n", "<cml><metadataList><metadata name=\"bogus\">"
										  "</metadata></metadataList></cml>\n"}) {
		std::ofstream(noneName, std::ios::binary) << text;
		StructureGroup unknown(wxString::FromUTF8(noneName), true);
		Check(unknown.ReadCMLFile() != 0 && unknown.structures.empty(),
			  std::string("an unknown library content is refused: ") + text);
	}
	std::remove(noneName);

	StructureGroup shipped(wxString::FromUTF8((src + "/resources/organics.cml").c_str()), false);
	Check(shipped.ReadCMLFile() == 0 && shipped.structures.size() == 11,
		  "a shipped library file reads");
}

int main(int argc, char ** argv) {
	if (argc != 2) {
		std::fprintf(stderr, "usage: %s <source directory>\n", argv[0]);
		return 2;
	}
	CheckSynthetic();
	CheckShipped(argv[1]);
	CheckFiles(argv[1]);
	return gFailures ? 1 : 0;
}
