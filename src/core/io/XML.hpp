/*
 *  (c) 2003 Iowa State University
 *      see the LICENSE file in the top level directory
 */

// XML.hpp
//
//	Custom XML building and parsing classes that can be used either to wrapper
//	other XML libraries or as a standalone parsing library
//
// Select type of XML parser (custom, Xerces v1 or 2)
// define "USEXERCESC" to activate the use of Xerces internally
// The code will automatically detect the use of Xerces v1.x or v2.x

#ifndef __XML__
#define __XML__

//#define UseXERCESC 1
#include <iostream>
#include <memory>
#include <optional>
#include <ostream>
#include <string>
#include <vector>

#ifdef UseXERCESC
#include <xercesc/util/XercesDefs.hpp>
#if (XERCES_VERSION_MAJOR > 1)
//xercesc namespace was introduced in 2.2
#if ((XERCES_VERSION_MAJOR == 2) && (XERCES_VERSION_MINOR > 1))
XERCES_CPP_NAMESPACE_USE
#endif

#include <xercesc/dom/DOMNode.hpp>
#include <xercesc/dom/DOMElement.hpp>
#include <xercesc/dom/DOMNodeList.hpp>
#include <xercesc/parsers/XercesDOMParser.hpp>

#else
#include <xercesc/dom/DOM.hpp>
#endif
#include <xercesc/framework/MemBufInputSource.hpp>
#endif

inline constexpr char trueXML[] = "true";
inline constexpr char falseXML[] = "false";

//Global library setup and teardown routines

bool XMLSetup(void);
void XMLShutdown(void);

//Exception thrown in the custom XML parsing routines
class XMLParseError {
private:
//	char *	ErrorMessage;
public:
	XMLParseError(void) {};
//	XMLParseError(char * foo) {ErrorMessage = foo;};
};

//Call to strip off a leading namespace qualifier
//The change is made in place
void StripNamespaceTag(std::string & name);

/// A name="value" pair. Owned by the XMLElement that holds it.
class XMLAttribute {
	private:
		std::string name;
		std::optional<std::string> value;	///< unset for an attribute made without a value
		int		namespaceID;
		
		XMLAttribute * next;	///< Next attribute of the same element; not owned
		friend class XMLElement;
		void setNextAttribute(XMLAttribute * n);
	public:
		XMLAttribute(void);
		XMLAttribute(const char * name, const char * value);
		XMLAttribute(const XMLAttribute &) = delete;	// next points into the owning element
		XMLAttribute & operator=(const XMLAttribute &) = delete;
		
		const char * getName(void) const {return name.c_str();};
		/// The value, or NULL if the attribute has none. Valid until the value changes or the attribute is destroyed.
		const char * getValue(void) const {return value ? value->c_str() : NULL;};
		void setName(const char * name);
		void setValue(const char * value);
		bool isName(const char * name) const;
		XMLAttribute * getNextAttribute(void) const {return next;};
		void StripNameSpaceTag(void) {::StripNamespaceTag(name);};
};

std::ostream & operator << (std::ostream & target, const XMLAttribute & toWrite);
class XMLElement;
struct WindowRect;

class XMLDocument {
private:
	std::unique_ptr<XMLElement>	root;
	std::unique_ptr<char[]>		Buffer;		///< Text to parse (NUL terminated); owned
	std::string		uri;
	long			bufferLength;
	bool			useCustom;
	
	void clear(void);
#ifdef UseXERCESC
	MemBufInputSource *	lSrc;
	friend std::ostream & operator << (std::ostream & target, const XMLDocument & toWrite);

	friend std::ostream& operator<<(std::ostream& target, DOMNode * toWrite);
	
	DOMDocument * 			doc;
	XercesDOMParser	*	parser;
	DOMDocument * getDOMDoc() const { return doc;};
#endif
public:
	XMLDocument(void);
	XMLDocument(const char * rootName, bool custom, const char * uri=NULL);
	/// The document takes the buffer, which must hold bufferLength characters followed by a NUL.
	XMLDocument(std::unique_ptr<char[]> MemBuffer, const long & bufferLength, bool custom);
	~XMLDocument(void);
	XMLDocument(const XMLDocument &) = delete;
	XMLDocument & operator=(const XMLDocument &) = delete;
	
	/// The root element, owned by the document; NULL before parse() succeeds.
	XMLElement * getDocumentRoot(void) const;
	bool Custom(void) const {return useCustom;};
	
	bool parse(void);
};

std::ostream & operator << (std::ostream & target, const XMLDocument & toWrite);

class XMLElementList;

class XMLElement {
	private:
		std::string		name;
		std::optional<std::string>	value;	///< text content; unset when the element has none
		std::vector<std::unique_ptr<XMLAttribute> >	attributes;	///< in document order
		std::vector<std::unique_ptr<XMLElement> >	children;	///< in document order
		XMLElement *	nextChild;	///< The following sibling, kept in step with the parent's children; not owned
		int				namespaceID;

#ifdef UseXERCESC
		friend XMLDocument::XMLDocument(const char * rootName,  bool custom, const char * uriReq);
		friend std::ostream & operator << (std::ostream & target, const XMLElement & toWrite);

		DOMElement * 	xElement;
		DOMDocument *	doc;	//reference to create child elements

		XMLElement(DOMElement * target, DOMDocument * d);
		XMLElement(DOMDocument * d, const char * name, const char * value=NULL);
		DOMElement * getDOMElement(void) const {return xElement;};
#endif
		void Initialize(void);
		friend bool XMLDocument::parse(void);
		XMLElement(const char * buffer, int & bytesConsumed, int recursionDepth);
		/// Parse the element starting at buffer (a std::make_unique cannot reach the private constructor).
		static std::unique_ptr<XMLElement> ParseElement(const char * buffer, int & bytesConsumed, int recursionDepth);
		/// Take the child into the list without touching any DOM tree
		void linkChild(std::unique_ptr<XMLElement> child);
		/// Add the attribute to the list without touching any DOM tree
		void addAttributeLocal(const char * name, const char * value);
	public:
		XMLElement(void);
		XMLElement(const char * name, const char * value=NULL);
		XMLElement(const XMLElement &) = delete;	// children and siblings are linked by pointer
		XMLElement & operator=(const XMLElement &) = delete;
		
		const char * getName(void) const {return name.c_str();};
		/// The text content, or NULL if there is none.
		const char * getValue(void) const {return value ? value->c_str() : NULL;};
		bool getBoolValue(bool & b) const;
		bool getDoubleValue(double & x) const;
		bool getLongValue(long & i) const;
		long getFloatArray(const long & count, float * array) const;
		long getFloatArray(const long & count, std::vector<float> & array) const;
		long getLongArray(const long & count, long * array) const;
		/** Read an array of long values into a vector.
		 * The array is assumed to be space separated.
		 * The return value is the number of items read in and stored in the vector.
		 * All items are appended to the vector.
		 * @param numExpected How many values are expected, at most this many will be read.
		 * @param array The vector to which the values will be appended.
		 */
		long getLongArray(const long & numExpected, std::vector<long> & array);
		const char * getAttributeValue(const char * name) const;
		bool getAttributeValue(const char * name, long & newvalue) const;
		bool getAttributeValue(const char * name, float & newvalue) const;
		bool getAttributeValue(const char * name, bool & result) const;
		void getRectAttribute(WindowRect & v) const;
		/// A non-owning snapshot of the children; the elements stay owned by this element
		/// and the list is valid until a child is added to or removed from it.
		XMLElementList getChildren(void) const;
		/// As getChildren, only the children with this name.
		XMLElementList getElementsByName(const char * name) const;
		bool isName(const char * name) const;
		inline XMLElement * getNextChild(void) const {return nextChild;};
		inline XMLElement * getFirstChild(void) const {return children.empty() ? NULL : children.front().get();};
		XMLAttribute * getFirstAttribute(void) const {return attributes.empty() ? NULL : attributes.front().get();};
		bool hasChildren(void) const {return !children.empty();};
		void addAttribute(const char * name, const char * value);
		void addAttribute(const char * name, const long & value);
		void addFloatAttribute(const char * name, const float & value);
		void addBoolAttribute(const char * name, bool value);
		void addRectAttribute(const WindowRect & v);
		/// Add a child at the end / at the front; this element owns it from here on.
		void appendChild(std::unique_ptr<XMLElement> child);
		void prependChild(std::unique_ptr<XMLElement> child);
		XMLElement * addChildElement(const char * name, const char * value=NULL);
		XMLElement * addChildElementToFront(const char * name, const char * value=NULL);
		/**
		 * Add a child element from a bool value
		 * @param name The name of the new element
		 * @param value The bool value to write as the text content of the element
		 */
		XMLElement * addBoolChildElement(const char * name, bool value);
		/** Create an array element of long values from the provided vector.
		 * Produces an element of the form:
		 * \<name title="title" size="count">1 2 3 4\</name>
		 * @param array The vector containing the values.
		 * @param name The name of the new element
		 * @param title The title attribute for the element
		 * @param count How many values should be output, if ommitted the entire vector.
		 */
		XMLElement * AddLongArray(const std::vector<long> & array, const char * name, const char * title, long count=-1);
		int getElementCount(const char * elementName) const;
		void ParseNamespaceTags(std::vector<std::string> & tagNames, std::vector<int> & tagIds);
		void StripNamespaceTags(void);
};

std::ostream & operator << (std::ostream & target, const XMLElement & toWrite);

/// A cheap value type: copy it freely, nothing to delete.
class XMLElementList {
	private:
		std::vector<XMLElement *>	elements;	///< not owned; the elements belong to their parent

	public:
		explicit XMLElementList(std::vector<XMLElement *> list);
		
		/// The element at index, or NULL if it is out of range.
		XMLElement * item(const int & index) const;
		int length(void) const {return (int) elements.size();};
};

#endif
