/*
 * XML reader and writer: the entities and character references the reader
 * decodes, checked byte by byte, and a write/read round trip of the characters
 * the writer escapes. Core library only.
 */

#include <ostream>
#include <memory>
#include <string>
#include <type_traits>
#include <vector>

#include "XML.hpp"  // not self-contained: needs the standard headers above
#include "Log.h"

#include <cstdio>
#include <cstring>
#include <sstream>
#include <string>

// Siblings and attributes are linked by pointer into their owner.
static_assert(!std::is_copy_constructible<XMLElement>::value, "XMLElement must not be copied");
static_assert(!std::is_copy_assignable<XMLElement>::value, "XMLElement must not be copied");
static_assert(!std::is_copy_constructible<XMLAttribute>::value, "XMLAttribute must not be copied");
static_assert(!std::is_copy_constructible<XMLDocument>::value, "XMLDocument must not be copied");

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
	auto buffer = std::make_unique<char[]>(text.size() + 1);
	memcpy(buffer.get(), text.c_str(), text.size() + 1);
	XMLDocument * doc = new XMLDocument(std::move(buffer), (long)text.size());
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
	XMLDocument out("root");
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

/// Element trees: children and attributes in order, siblings linked, everything freed with the root.
void CheckOwnershipTree() {
	const int count = 20000;	// far more than any fixed initial capacity
	{
		XMLDocument doc("root");
		XMLElement * root = doc.getDocumentRoot();
		Check(root != NULL && strcmp(root->getName(), "root") == 0, "document root name");
		Check(root->getValue() == NULL, "an element made without text has no value");
		Check(!root->hasChildren() && root->getFirstAttribute() == NULL, "new root is empty");
		for (int i = 0; i < 30; i++) root->addAttribute("n", (long) i);
		root->addAttribute("name", "value");
		for (int i = 0; i < count; i++) {
			XMLElement * child = root->addChildElement("item", std::to_string(i).c_str());
			child->addAttribute("id", (long) i);
			child->addChildElement("leaf", "x")->addAttribute("k", "v");
		}
		XMLElement * first = root->addChildElementToFront("first", "f");
		Check(root->getFirstChild() == first, "child added to the front is first");
		Check(first->getNextChild() != NULL && strcmp(first->getNextChild()->getValue(), "0") == 0,
			"front child links to the old first child");

		int seen = 0;
		bool inOrder = true;
		for (XMLElement * c = first->getNextChild(); c != NULL; c = c->getNextChild(), seen++) {
			if (strcmp(c->getValue(), std::to_string(seen).c_str()) != 0) inOrder = false;
			long id = -1;
			if (!c->getAttributeValue("id", id) || id != seen) inOrder = false;
			if (c->getFirstChild() == NULL || c->getFirstChild()->getNextChild() != NULL) inOrder = false;
		}
		Check(seen == count && inOrder, "children in order with their attributes");

		int attrs = 0;
		for (XMLAttribute * a = root->getFirstAttribute(); a != NULL; a = a->getNextAttribute()) attrs++;
		Check(attrs == 31, "attribute chain is complete");
		CheckText(root->getAttributeValue("name"), "value", "attribute lookup");
		Check(root->getAttributeValue("absent") == NULL, "missing attribute is NULL");

		Check(root->getElementCount("item") == count, "element count by name");
		XMLElementList items = root->getElementsByName("item");
		Check(items.length() == count && items.item(count - 1) != NULL && items.item(count) == NULL
			&& items.item(-1) == NULL, "elements by name, item() out of range is NULL");
		XMLElementList all = root->getChildren();
		Check(all.length() == count + 1 && all.item(0) == first, "all children");
	}	// the whole tree is freed here (checked by the leak sanitizer)

	XMLElement top("a", "text");
	CheckText(top.getValue(), "text", "value given at construction");
	XMLAttribute attribute("n", "v");
	CheckText(attribute.getName(), "n", "attribute name");
	CheckText(attribute.getValue(), "v", "attribute value");
	attribute.setValue("w");
	attribute.setName("m");
	CheckText(attribute.getValue(), "w", "attribute value replaced");
	Check(attribute.isName("m") && !attribute.isName("n"), "attribute name replaced");
	XMLAttribute bare("n", NULL);
	Check(bare.getValue() == NULL, "an attribute made without a value has none");
}

/// A parsed document: many siblings (parsing must stay linear), and namespace tags stripped.
void CheckParsedTree() {
	std::string text = "<ns:top ns:a=\"1\">";
	const int count = 50000;
	for (int i = 0; i < count; i++) text += "<ns:c k=\"" + std::to_string(i) + "\">v</ns:c>";
	text += "</ns:top>";
	std::unique_ptr<XMLDocument> doc(Parse(text));
	if (!doc) return;
	XMLElement * root = doc->getDocumentRoot();
	CheckText(root->getName(), "top", "namespace tag stripped from the element");
	CheckText(root->getAttributeValue("a"), "1", "namespace tag stripped from the attribute");
	Check(root->getElementCount("c") == count, "all siblings parsed");
	XMLElementList kids = root->getChildren();
	long k = -1;
	Check(kids.item(count - 1)->getAttributeValue("k", k) && k == count - 1, "last sibling");
	CheckText(kids.item(7)->getValue(), "v", "sibling text");

	// Deep nesting: freed by the root's destructor.
	std::string deep;
	const int depth = 500;
	for (int i = 0; i < depth; i++) deep += "<d>";
	for (int i = 0; i < depth; i++) deep += "</d>";
	std::unique_ptr<XMLDocument> nested(Parse(deep));
	Check(nested != NULL, "deeply nested document parses");

	// A document that fails to parse leaves no root and frees what it built.
	auto buffer = std::make_unique<char[]>(32);
	strcpy(buffer.get(), "<a><b></a>");
	XMLDocument broken(std::move(buffer), 10);
	Check(!broken.parse() && broken.getDocumentRoot() == NULL, "mismatched tags fail without a root");
}

/// A token too long for the reader's copy buffer (63 characters or more) is read
/// from the value itself: it must give the same numbers as a short one.
void CheckLongArrayTokens() {
	const std::string text = "<a>7 " + std::string(70, '0') + "8 -9</a>";
	std::unique_ptr<XMLDocument> doc(Parse(text));
	if (!doc) return;
	XMLElement * a = doc->getDocumentRoot();

	std::vector<long> longs;
	Check(a->getLongArray(3, longs) == 3 && longs == std::vector<long>{7, 8, -9},
		  "long token, long vector");
	long longArray[3] = {0, 0, 0};
	Check(a->getLongArray(3, longArray) == 3 && longArray[0] == 7 && longArray[1] == 8 &&
			  longArray[2] == -9,
		  "long token, long array");
	std::vector<float> floats;
	Check(a->getFloatArray(3, floats) == 3 && floats == std::vector<float>{7.0f, 8.0f, -9.0f},
		  "long token, float vector");
	float floatArray[3] = {0, 0, 0};
	Check(a->getFloatArray(3, floatArray) == 3 && floatArray[0] == 7 && floatArray[1] == 8 &&
			  floatArray[2] == -9,
		  "long token, float array");

	// Appends: what was in the vector stays.
	std::vector<long> appended{1};
	Check(a->getLongArray(2, appended) == 2 && appended == std::vector<long>{1, 7, 8},
		  "long values are appended");
}

/// A document that cannot be parsed is logged, not only refused.
void CheckParseFailureIsLogged() {
	std::vector<std::string> errors;
	mmp::SetLogSink([&errors](const mmp::LogRecord & record) {
		if (record.level == mmp::LogLevel::Error) errors.push_back(record.message);
	});
	auto buffer = std::make_unique<char[]>(32);
	strcpy(buffer.get(), "<a><b></a>");
	XMLDocument broken(std::move(buffer), 10);
	Check(!broken.parse(), "mismatched tags do not parse");
	mmp::SetLogSink({});
	Check(errors.size() == 1 && errors[0] == "Parsing XML failed: the document is malformed",
		  "the parse failure is logged");
}

}  // namespace

int main() {
	CheckParseFailureIsLogged();
	CheckLongArrayTokens();
	CheckTextEntities();
	CheckUnknownReference();
	CheckAttributeEntities();
	CheckRoundTrip();
	CheckOwnershipTree();
	CheckParsedTree();
	if (gFailures == 0) printf("xml: all checks passed\n");
	return gFailures == 0 ? 0 : 1;
}
