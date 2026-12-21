/*
 * XML reader and writer: the entities and character references the reader
 * decodes, checked byte by byte, and a write/read round trip of the characters
 * the writer escapes. Core library only.
 */

#include <ostream>
#include <string>
#include <vector>

#include "XML.hpp"  // not self-contained: needs the standard headers above

#include <cstdio>
#include <cstring>
#include <sstream>
#include <string>

namespace {

int gFailures = 0;

void Check(bool ok, const std::string & what) {
	if (!ok) {
		printf("FAIL: %s\n", what.c_str());
		gFailures++;
	}
}

/// "\r" and the like are unreadable in a failure message: show every byte.
std::string Hex(const char * text) {
	std::string out;
	char byte[8];
	for (; text != NULL && *text; text++) {
		snprintf(byte, sizeof(byte), "%02X ", (unsigned char)*text);
		out += byte;
	}
	return out;
}

void CheckText(const char * actual, const char * expected, const std::string & what) {
	const bool ok = actual != NULL && strcmp(actual, expected) == 0;
	Check(ok, what + ": got [" + Hex(actual) + "] expected [" + Hex(expected) + "]");
}

/// Parse a document held in a string; the XMLDocument takes the buffer.
XMLDocument * Parse(const std::string & text) {
	char * buffer = new char[text.size() + 1];
	memcpy(buffer, text.c_str(), text.size() + 1);
	XMLDocument * doc = new XMLDocument(buffer, (long)text.size(), true);
	if (!doc->parse() || doc->getDocumentRoot() == NULL) {
		Check(false, "parse: " + text);
		delete doc;
		return NULL;
	}
	return doc;
}

/// Entities in element text: the reader decodes &amp; &lt; &gt; and &#xD;.
void CheckTextEntities() {
	XMLDocument * doc = Parse("<a><t>x&amp;y&lt;z&gt;w&#xD;v</t></a>");
	if (doc == NULL) return;
	XMLElement * t = doc->getDocumentRoot()->getFirstChild();
	Check(t != NULL, "text element exists");
	if (t != NULL) CheckText(t->getValue(), "x&y<z>w\rv", "text entities");
	delete doc;
}

/// An & that starts nothing the reader knows is kept as it is.
void CheckUnknownReference() {
	XMLDocument * doc = Parse("<a><t>p&q&#x41;r</t></a>");
	if (doc == NULL) return;
	XMLElement * t = doc->getDocumentRoot()->getFirstChild();
	Check(t != NULL, "unknown reference element exists");
	if (t != NULL) CheckText(t->getValue(), "p&q&#x41;r", "unknown references stay");
	delete doc;
}

/// Entities in attribute values: the five named ones and the three white space references.
void CheckAttributeEntities() {
	XMLDocument * doc = Parse("<a v=\"&amp;&lt;&gt;&quot;&apos;&#xA;&#xD;&#x9;\"><t/></a>");
	if (doc == NULL) return;
	CheckText(doc->getDocumentRoot()->getAttributeValue("v"), "&<>\"'\n\r\t", "attribute entities");
	delete doc;
}

/// What the writer escapes comes back as it was, in text and in attribute values.
void CheckRoundTrip() {
	const char * text = "a&b<c>d\re\rf";
	const char * attribute = "&<>\"'\n\r\t end";
	XMLDocument out("root", true);
	XMLElement * child = out.getDocumentRoot()->addChildElement("t", text);
	child->addAttribute("v", attribute);
	std::ostringstream written;
	written << *(out.getDocumentRoot());
	Check(written.str().find("&#xD;") != std::string::npos, "the writer encodes a carriage return as &#xD;");
	XMLDocument * doc = Parse(written.str());
	if (doc == NULL) return;
	XMLElement * back = doc->getDocumentRoot()->getFirstChild();
	Check(back != NULL, "round trip element exists");
	if (back != NULL) {
		CheckText(back->getValue(), text, "text round trip");
		CheckText(back->getAttributeValue("v"), attribute, "attribute round trip");
	}
	delete doc;
}

}  // namespace

int main() {
	CheckTextEntities();
	CheckUnknownReference();
	CheckAttributeEntities();
	CheckRoundTrip();
	if (gFailures == 0) printf("xml: all checks passed\n");
	return gFailures == 0 ? 0 : 1;
}
