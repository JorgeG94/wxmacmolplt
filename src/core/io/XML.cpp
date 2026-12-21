/*
 *  (c) 2003-2005 Iowa State University
 *      see the LICENSE file in the top level directory
 */

//	XML.cpp
//
//	Custom XML classes with a DOM-like interface. The implementation can use
//	either custom parsing functions or act as a wrapper for Xercesc
//

#include <vector>
#include <string>
#include <sstream>
#include "Globals.h"	// WindowRect
#include "XML.hpp"
#include <iostream>
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <cctype>
#ifdef UseXERCESC
#include <xercesc/util/PlatformUtils.hpp>
#if (XERCES_VERSION_MAJOR > 1)
#include <xercesc/dom/DOM.hpp>
#else
#include <xercesc/parsers/DOMParser.hpp>
#endif
#endif

#ifndef _MSC_VER
#include <strings.h>
#endif

using std::cerr;
using std::endl;

//using BambooLib::logger;

bool XMLSetup(void) {
	bool result = false;
	//Nothing todo for custom parser
#ifdef UseXERCESC
	try {
		XMLPlatformUtils::Initialize();
	}
	catch(const XMLException& toCatch) {
		cerr << "Error during Xerces-c Initilization.\n"
			<< " Exception message:"
			<< XMLString::transcode(toCatch.getMessage()) << endl;
		result = true;
	}
#endif

	return result;
}

void XMLShutdown(void) {
	//Nothing todo for custom parser
#ifdef UseXERCESC
	XMLPlatformUtils::Terminate();
#endif
}

//simple memory initializer
void XMLDocument::clear(void) {
	root.reset();
	Buffer.reset();
	uri.clear();
	bufferLength = 0;
	useCustom = true;

#ifdef UseXERCESC
	doc = NULL;
	parser = NULL;
	lSrc = NULL;
#endif
}

XMLDocument::XMLDocument(void) {
	clear();
}


XMLDocument::XMLDocument(const char * rootName,  bool custom, const char * uriReq) {
	clear();
	
	useCustom = custom;
	
	if (uriReq != NULL) {
		uri = uriReq;
	} else {	//add a default uri
		uri = "http://sss.scl.ameslab.gov/";
	}

#ifdef UseXERCESC
	if (!custom) {
#if (XERCES_VERSION_MAJOR > 1)
			XMLCh * be = XMLString::transcode(rootName);
			XMLCh * xuri = XMLString::transcode(uri.c_str());
			static const XMLCh gLS[] = { chLatin_L, chLatin_S, chNull };
		DOMImplementation * di = DOMImplementationRegistry::getDOMImplementation(gLS);
		doc = di->createDocument(xuri, be, NULL);

#if (XERCES_VERSION_MINOR > 1)
		XMLString::release(&be);
		XMLString::release(&xuri);
#else
		delete be;
		delete xuri;
#endif
		
		root.reset(new XMLElement(doc->getDocumentElement(), doc));
#else
		DOM_DOMImplementation impl;
		doc = impl.createDocument("http://sss.scl.ameslab.gov/", rootName, DOM_DocumentType());

		DOM_Element t = doc.getDocumentElement();
		root.reset(new XMLElement(t, doc));
#endif
	} else
#endif
	{
		root = std::make_unique<XMLElement>(rootName);
	}
}

XMLDocument::XMLDocument(std::unique_ptr<char[]> MemBuffer, const long & bufLength, bool custom) {
	clear();
	useCustom = custom;
	Buffer = std::move(MemBuffer);
	bufferLength = bufLength;
}

XMLDocument::~XMLDocument(void) {
#ifdef UseXERCESC
	if (parser!=NULL) delete parser;
#if (XERCES_VERSION_MAJOR > 1)
	else if(doc != NULL)
	{
		delete doc;
	}
#endif
	if (lSrc != NULL) delete lSrc;
	
#endif
	//root, uri and Buffer free themselves
}

bool XMLDocument::parse(void) {
	bool errorsOccurred = false;
	if (!Buffer) return false;	//nothing to parse

#ifdef UseXERCESC
	if (!useCustom) {
		try {
#if (XERCES_VERSION_MAJOR > 1)
			parser = new XercesDOMParser;
#else
			parser = new DOMParser;
#endif
			lSrc = new MemBufInputSource((XMLByte *) Buffer.get(), bufferLength,
				"ServerRequest", false);
			parser->parse(*lSrc);
			errorsOccurred = (parser->getErrorCount() > 0)?true:false;  
		}
		catch(const XMLException& e) {
			cerr << "An error occured during parsing\n   Message: "
				<< e.getMessage() << endl;
			errorsOccurred = true;
		}
#if (XERCES_VERSION_MAJOR > 1)
		catch (const DOMException& e)
#else
		catch (const DOM_DOMException& e)
#endif
		{
			cerr << "A DOM error occured during parsing\n   DOMException code: "
				<< e.code << endl;
			errorsOccurred = true;
		}
		catch (...)
		{
			cerr << "An error occured during parsing\n " << endl;
			errorsOccurred = true;
		}

		if(!errorsOccurred) {
#if (XERCES_VERSION_MAJOR > 1)
			doc = parser->getDocument();
			DOMElement * xroot = doc->getDocumentElement();
#else
			doc = parser->getDocument();
			DOM_Element xroot = doc.getDocumentElement();
#endif
			if (xroot != NULL) {
				root.reset(new XMLElement(xroot, doc));
			}
		}
	} else
#endif
	{	//simple XML parser
		int p=0, i;
		while (Buffer[p] != '<') {
			if (Buffer[p] == '\0') return false;	//parsing failed
			p++; //advance to the first element token
		}
		if (Buffer[p+1] == '?') {	//parse for uri declaration
			p++;
			while (std::isspace(Buffer[p])) p++;
			if ((!strncmp("xml", &(Buffer[p]), 3))&&(std::isspace(Buffer[p+3]))) { //xml header declaration
			}
			while ((Buffer[p]!='\0')&& !((Buffer[p]=='?')&&(Buffer[p+1]=='>'))) p++;
			while (Buffer[p] != '<') {	//Advance to the start of the root element
				if (Buffer[p] == '\0') return false;	//parsing failed
				p++; //advance to the first element token
			}
		}
		try {
			i=0;
			root = XMLElement::ParseElement(&(Buffer[p]), i, 0);
			//Basic parsing is finished. Now process Namespace information
			//I think I need something like two vectors, one for tags, one for namespace ids
			std::vector<std::string> tagNames;
			std::vector<int> tagIds;
			root->ParseNamespaceTags(tagNames, tagIds);
			//Finally clear off namespace tags
			root->StripNamespaceTags();
		}
		catch (...) {
			root.reset();
			errorsOccurred = true;
		}
	}

	if (errorsOccurred) {
//		logger.logEvent("XMLDocument: Error parsing message:", QLOG_ERR);
//		if (Buffer)
//			logger.logEvent(Buffer, QLOG_ERR);
	}
	return (!errorsOccurred);
}

XMLElement * XMLDocument::getDocumentRoot(void) const {
	return root.get();
}

std::ostream & operator << (std::ostream & target, const XMLDocument & toWrite) {
	if (toWrite.getDocumentRoot() != NULL) {
		target << "<?xml version=\"1.0\" encoding=\"UTF-8\" ?>\n";
#ifdef UseXERCESC
		if (!toWrite.Custom()) {
#if (XERCES_VERSION_MAJOR > 1)
			DOMDocument * d;
#else
			DOM_Document d;
#endif
			d = toWrite.getDOMDoc();
			target << d;
		} else
#endif
		{
			target << *(toWrite.getDocumentRoot());
		}
	}
	return target;
}

XMLAttribute::XMLAttribute(void) {
	next = NULL;
	namespaceID = 0;
}


XMLAttribute::XMLAttribute(const char * n, const char * v) {
	next = NULL;
	namespaceID = 0;
	if (n != NULL) {
		name = n;
		if (v != NULL) value = std::string(v);
	}
}

void XMLAttribute::setNextAttribute(XMLAttribute * n) {
	if ((n != NULL)&&(next == NULL)) next = n;
}

void XMLAttribute::setName(const char * n) {
	if (n) name = n;
}

void XMLAttribute::setValue(const char * v) {
	if (v) value = std::string(v);
}

bool XMLAttribute::isName(const char * target) const {
	bool result = false;
	
	if (name == target) result = true;
	
	return result;
}

//Attribute values are written inside double quotes: escape what XML reserves
//there, and the white space an attribute value would otherwise lose.
static void WriteEscapedAttributeValue(std::ostream & target, const char * value) {
	if (value == NULL) return;
	for (; *value; value++) {
		switch (*value) {
			case '&': target << "&amp;"; break;
			case '<': target << "&lt;"; break;
			case '>': target << "&gt;"; break;
			case '"': target << "&quot;"; break;
			case '\n': target << "&#xA;"; break;
			case '\r': target << "&#xD;"; break;
			case '\t': target << "&#x9;"; break;
			default: target << *value;
		}
	}
}
//Undo WriteEscapedAttributeValue. Anything else after an & is kept
//as it is, so files written before values were escaped read as before.
static std::string UnescapeAttributeValue(const char * in, size_t length) {
	static const struct {const char * entity; char character;} entities[] = {
		{"&amp;", '&'}, {"&lt;", '<'}, {"&gt;", '>'}, {"&quot;", '"'}, {"&apos;", '\''},
		{"&#xA;", '\n'}, {"&#xD;", '\r'}, {"&#x9;", '\t'}};
	std::string out;
	out.reserve(length);
	const char * end = in + length;
	while (in < end) {
		bool replaced = false;
		if (*in == '&') {
			for (const auto & e : entities) {
				const size_t len = strlen(e.entity);
				if ((size_t)(end - in) >= len && !strncmp(in, e.entity, len)) {
					out += e.character;
					in += len;
					replaced = true;
					break;
				}
			}
		}
		if (!replaced) out += *in++;
	}
	return out;
}

std::ostream & operator << (std::ostream & target, const XMLAttribute & toWrite) {
	target << toWrite.getName() << "=\"";
	WriteEscapedAttributeValue(target, toWrite.getValue());
	target << "\"";
	return target;
}

void XMLElement::Initialize(void) {
	nextChild = NULL;
	namespaceID = 0;
	
#ifdef UseXERCESC
	xElement = NULL;
	doc = NULL;
#endif
}

XMLElement::XMLElement(void) {
	Initialize();
}
XMLElement::XMLElement(const char * Buffer, int & bytesConsumed, int recursionDepth) {
	Initialize();
		//Upon entry Buffer should point to the opening <
	int p=1, i;
	while (std::isspace(Buffer[p])) p++;
	i = p;
	while ((!std::isspace(Buffer[i]))&&(Buffer[i]!='>')&&(Buffer[i]!='/')) {
		if (Buffer[i]=='\0') throw XMLParseError();
		i++;
	}
	if ((i-p)<=0) throw XMLParseError();
	name.assign(&(Buffer[p]), (size_t)(i-p));
	p = i;
	bool done=false;
	while (!done) {
		while (std::isspace(Buffer[p])) p++;
		if (Buffer[p]=='\0') {
			bytesConsumed = p;
			return;
		}
		if (Buffer[p] == '>') {//done with attributes, move on to children
			p++;
			break;
		}
		if ((Buffer[p] =='/')&&(Buffer[p+1]=='>')) {//close element, no children
			bytesConsumed = p+2;
			return;
		}
		i = p;
		while (Buffer[i]!='=') {
			if (Buffer[i]=='\0') throw XMLParseError();
			if ((Buffer[i]=='>')||(Buffer[i]=='/')) throw XMLParseError(); //illegal in this context
			i++;
		}
		int j = i+1;
		while (std::isspace(Buffer[j])) j++;
		if (Buffer[j]!='\"') throw XMLParseError();
		j++;
		int k = j+1;
		while (Buffer[k]!='\"') {	//find end of attribute value
			if (Buffer[k]=='\0') throw XMLParseError();
			k++;
		}
		if ((i-p)>0) {
			const std::string tname(&(Buffer[p]), (size_t)(i-p));
			const std::string tval = UnescapeAttributeValue(&(Buffer[j]), (size_t)(k-j));
			addAttribute(tname.c_str(), tval.c_str());
		}
		p = k+1;
	}
	//Have reached the element content (text node or child elements)
	int cstart = p;
	while (std::isspace(Buffer[p])) p++;
	if ((Buffer[p]=='<')&&(Buffer[p+1]!='/')) {	//one or more child nodes
		done = false;
		while (!done) {
			int b=0;
			appendChild(ParseElement(&(Buffer[p]), b, recursionDepth+1));
			p+=b;
			while (std::isspace(Buffer[p])) p++;
			if ((Buffer[p]=='<')&&(Buffer[p+1]=='/')) done=true;
		}
	} else {	//text node
		int textEnd = p;
		while ((Buffer[textEnd]!='<')&&(Buffer[textEnd]!='\0')) textEnd++;
		if (Buffer[textEnd]=='\0') throw XMLParseError();
		std::string text;
		text.reserve((size_t)(textEnd-cstart));
		//copy string over and de-hash several special chars
		int c;
		for (c=0; c<(textEnd-cstart); c++) {
			if (Buffer[cstart+c]!='&') {
				text += Buffer[cstart+c];
			} else {
				if (!strncmp("&amp;", &(Buffer[cstart+c]), 5)) {
					text += '&';
					c += 4;
				} else if (!strncmp("&lt;", &(Buffer[cstart+c]), 4)) {
					text += '<';
					c += 3;
				} else if (!strncmp("&gt;", &(Buffer[cstart+c]), 4)) {
					text += '>';
					c += 3;
				} else if (!strncmp("&#xD;", &(Buffer[cstart+c]), 5)) {
					text += '\r';
					c += 4;
				} else {	//some other hash or an illegal char
					text += '&';
				}
			}
		}
		value = std::move(text);
		p = textEnd;
	}
	//should be at the beginning of the closing element
	if ((Buffer[p]=='<')&&(Buffer[p+1]!='/')) throw XMLParseError();
	p+=2;
	while (std::isspace(Buffer[p])) p++;
	i=p;
	while ((Buffer[i]!='>')&&!std::isspace(Buffer[i])) {
		if (Buffer[i] == '\0') throw XMLParseError();
		i++;
	}
	if (strncmp(name.c_str(), &(Buffer[p]), (i-p))) {	//a closing tag doesn't match the opening!
		throw XMLParseError();
	}
	p += (int) name.size();
	while (std::isspace(Buffer[p])) p++;
	if (Buffer[p]=='>') p++;	//This should always be true!
	
	bytesConsumed = p;
}

XMLElement::XMLElement(const char * n, const char * v) {
	Initialize();
	
	if (n != NULL) {
		name = n;
		if (v != NULL) value = std::string(v);
	}
}
std::unique_ptr<XMLElement> XMLElement::ParseElement(const char * buffer, int & bytesConsumed, int recursionDepth) {
	return std::unique_ptr<XMLElement>(new XMLElement(buffer, bytesConsumed, recursionDepth));
}
#ifdef UseXERCESC
#if (XERCES_VERSION_MAJOR > 1)
XMLElement::XMLElement(DOMElement * target, DOMDocument * d) {
	Initialize();

	xElement = target;
	doc = d;
	const XMLCh * xName = xElement->getTagName();
	if (xName != NULL) {
		char * sname = XMLString::transcode(xName);
		name = sname;
		XMLString::release(&sname);
	}

	DOMNamedNodeMap * attributes = xElement->getAttributes();
	int attrCount = attributes->getLength();
	for (int i = 0; i < attrCount; i++) {
		DOMNode * attribute = attributes->item(i);
	    const XMLCh * dsname = attribute->getNodeName();
	    char * sname = XMLString::transcode(dsname);
		const XMLCh * dsvalue =  attribute->getNodeValue();
		char * svalue = XMLString::transcode(dsvalue);
		addAttributeLocal(sname, svalue);
		if (sname) delete [] sname;
		if (svalue) delete [] svalue;
	}

	DOMNodeList * elist = xElement->getChildNodes();
	for (int i=0; i<elist->getLength(); i++) {
		DOMNode * node = elist->item(i);
		switch (node->getNodeType()) {
			case DOMNode::TEXT_NODE:
				{
					const XMLCh * xValue = node->getNodeValue();
					if (xValue != NULL) {
						char * svalue = XMLString::transcode(xValue);
						value = std::string(svalue);
						XMLString::release(&svalue);
					}
				}
			break;
			case DOMNode::ELEMENT_NODE :
				linkChild(std::unique_ptr<XMLElement>(new XMLElement((DOMElement *) node, doc)));
			break;
		}
	}
}
XMLElement::XMLElement(DOMDocument * d, const char * elementName, const char * elementValue) {
	Initialize();
	
	doc = d;

		XMLCh * c = XMLString::transcode(elementName);
	xElement = doc->createElement(c);
#if (XERCES_VERSION_MINOR > 1)
	XMLString::release(&c);
#else
	delete c;
#endif
	
	if (elementValue != NULL) {
		c = XMLString::transcode(elementValue);
		DOMText * ltext = doc->createTextNode(c);
		xElement->appendChild(ltext);
#if (XERCES_VERSION_MINOR > 1)
		XMLString::release(&c);
#else
		delete c;
#endif
	}
}
#else
XMLElement::XMLElement(DOM_Element & target, DOM_Document d) {
	Initialize();

	xElement = target;
	doc = d;
	DOMString xName = xElement.getTagName();
	if (xName != NULL) {
		char * sname = xName.transcode();
		name = sname;
		delete [] sname;	//memory from the DOM library's transcode
	}

	DOM_NamedNodeMap attributes = xElement.getAttributes();
	int attrCount = attributes.getLength();
	for (int i = 0; i < attrCount; i++) {
		DOM_Node  attribute = attributes.item(i);
	    DOMString dsname = attribute.getNodeName();
	    char * sname = dsname.transcode();
		DOMString dsvalue =  attribute.getNodeValue();
		char * svalue = dsvalue.transcode();
		addAttributeLocal(sname, svalue);
		if (sname) delete [] sname;
		if (svalue) delete [] svalue;
	}
	
	DOM_NodeList elist = xElement.getChildNodes();
	for (int i=0; i<elist.getLength(); i++) {
		DOM_Node node = elist.item(i);
		switch (node.getNodeType()) {
			case DOM_Node::TEXT_NODE:
				{
					DOMString xValue = node.getNodeValue();
					if (xValue != NULL) {
						char * svalue = xValue.transcode();
						value = std::string(svalue);
						delete [] svalue;	//memory from the DOM library's transcode
					}
				}
			break;
			case DOM_Node::ELEMENT_NODE:
				linkChild(std::unique_ptr<XMLElement>(new XMLElement((DOM_Element &) node, doc)));
			break;
		}
	}
}
XMLElement::XMLElement(DOM_Document d, const char * elementName, const char * elementValue) {
	Initialize();

	doc = d;

	xElement = doc.createElement(elementName);
	if (elementValue != NULL) {
		DOM_Text ltext = doc.createTextNode(elementValue);
		xElement.appendChild(ltext);
	}
}
#endif
#endif

void XMLElement::linkChild(std::unique_ptr<XMLElement> child) {
	if (!children.empty()) children.back()->nextChild = child.get();
	child->nextChild = NULL;
	children.push_back(std::move(child));
}

void XMLElement::addAttributeLocal(const char * n, const char * v) {
	auto a = std::make_unique<XMLAttribute>(n, v);
	if (!attributes.empty()) attributes.back()->setNextAttribute(a.get());
	attributes.push_back(std::move(a));
}

XMLElement * XMLElement::addChildElement(const char * elementName,
		const char * elementValue) {
	std::unique_ptr<XMLElement> child;
#ifdef UseXERCESC
	if (doc != NULL) {
		child.reset(new XMLElement(doc, elementName, elementValue));
	} else
#endif
	{
		child = std::make_unique<XMLElement>(elementName, elementValue);
	}
	XMLElement * result = child.get();
	appendChild(std::move(child));
	return result;
}
XMLElement * XMLElement::addBoolChildElement(const char * myName, bool myValue) {
	XMLElement * result=NULL;
	if (myValue) result = addChildElement(myName, trueXML);
	else result = addChildElement(myName, falseXML);
	return result;
}
XMLElement * XMLElement::addChildElementToFront(const char * elementName, const char * elementValue)
{
	std::unique_ptr<XMLElement> child;
#ifdef UseXERCESC
	if (doc != NULL) 
	{
		child.reset(new XMLElement(doc, elementName, elementValue));
	} 
	else
#endif
	{
		child = std::make_unique<XMLElement>(elementName, elementValue);
	}
	XMLElement * result = child.get();
	prependChild(std::move(child));
	return result;
}
const char * XMLElement::getAttributeValue(const char * target) const {
	const char * result = NULL;

	for (const auto & a : attributes) {
		if (a->isName(target)) {
			result = a->getValue();
			break;
		}
	}
	
	return result;
}

bool XMLElement::getAttributeValue(const char * target, long & result) const {
	bool success = false;
	const char * val = getAttributeValue(target);
	if (val) {
		if (strlen(val)>0) {
			long temp;
			char * end;
			temp = strtol(val, &end, 0);
			if (end[0] == '\0') { 
				result = temp;
				success = true;
			}
	//		sscanf(val, "%ld", &temp);
		}
	}
	return success;
}

bool XMLElement::getAttributeValue(const char * target, float & result) const {
	bool success = false;
	const char * val = getAttributeValue(target);
	if (val) {
		if (strlen(val)>0) {
			double temp;
			char * end;
			temp = strtod(val, &end);
			if (end[0] == '\0') { 
				result = (float) temp;
				success = true;
			}
			//		sscanf(val, "%f", &temp);
		}
	}
	return success;
}

bool XMLElement::getAttributeValue(const char * target, bool & result) const {
	bool success = false;
	const char * val = getAttributeValue(target);
	if (val) {
		if (strlen(val)>0) {
			if (!strcmp(val, trueXML)) {
				result = true;
				success = true;
			} else if (!strcmp(val, falseXML)) {
				result = false;
				success = true;
			}
		}
	}
	return success;
}

bool XMLElement::isName(const char * target) const {
	bool result = false;
	
	if (name == target) result = true;
	
	return result;
}

// Case-insensitive equality of two C strings (strcasecmp is not available on MSVC).
static bool equalsIgnoreCase(const char * a, const char * b) {
#ifdef _MSC_VER
	return _stricmp(a, b) == 0;
#else
	return strcasecmp(a, b) == 0;
#endif
}

bool XMLElement::getBoolValue(bool & b) const {
	const char * value = getValue();
	bool result = false;
	if (value) {
		if (equalsIgnoreCase(value, trueXML)) {
			result = true;
			b = true;
		} else if (equalsIgnoreCase(value, falseXML)) {
			result = true;
			b = false;
		}
	}
	return result;
}
bool XMLElement::getDoubleValue(double & x) const {
	const char * value = getValue();
	bool result = false;
	
	if (value) {
		char * test;
		double temp = strtod(value, &test);
		if ((test != value)&&(test[0]=='\0')) {
			x = temp;
			result = true;
		}
	}
	return result;
}
bool XMLElement::getLongValue(long & i) const {
	const char * value = getValue();
	bool result = false;
	
	if (value) {
		char * test;
		long temp = strtol(value, &test, 0);
		if ((test != value)&&(test[0]=='\0')) {
			i = temp;
			result = true;
		}
	}
	return result;
}
inline constexpr int kMaxCopyBuffer = 63;
long XMLElement::getFloatArray(const long & count, float * array) const {
	const char * value = getValue();
	long readsofar=0;
	if ((array != NULL)&&(value!=NULL)) {
		long pos=0;
		int nchar;
		char line[kMaxCopyBuffer+1];
	// It appears that internally sscanf internally calls strlen. For very large arrays this results in
	// scanning the text string many times over a progressively smaller range, but still takes significant time.
	// Simply copying the next value in the space delimited string over to a buffer and parsing that buffer results
	// a major improvement in performance.
		for (; readsofar<count; readsofar++) {
			nchar = 0;
			int itemCount = 0;
			while ((value[pos] == ' ')&&(value[pos]!='\0')) pos++;
			while ((value[pos] != ' ')&&(value[pos]!='\0')&&(nchar<kMaxCopyBuffer)) {
				line[nchar] = value[pos];
				nchar++;
				pos++;
			}
			line[nchar] = '\0';
			if (nchar < kMaxCopyBuffer) {
				itemCount = sscanf(line, "%f",
								   &(array[readsofar]));
			} else {
		// The following should be equivelent but is slow for very large strings
		// Switch to this code if the copy didn't fit in the buffer for some reason
				pos -= nchar;
				itemCount = sscanf(&(value[pos]), "%f%n",
							   &(array[readsofar]), &nchar);
				pos += nchar;
			}
			if (itemCount != 1) {	//Just break and return what we have read in so far
				break;
			}
		}
	}
	return readsofar;
}
long XMLElement::getFloatArray(const long & count, std::vector<float> & array) const {
	const char * value = getValue();
	long readsofar=0;
	if (value!=NULL) {
		long pos=0;
		int nchar;
		float temp;
		char line[kMaxCopyBuffer+1];
		for (; readsofar<count; readsofar++) {
			nchar = 0;
			int itemCount = 0;
			while ((value[pos] == ' ')&&(value[pos]!='\0')) pos++;
			while ((value[pos] != ' ')&&(value[pos]!='\0')&&(nchar<kMaxCopyBuffer)) {
				line[nchar] = value[pos];
				nchar++;
				pos++;
			}
			line[nchar] = '\0';
			if (nchar < kMaxCopyBuffer) {
				itemCount = sscanf(line, "%f", &temp);
			} else {
				// The following should be equivelent but is slow for very large strings
				// Switch to this code if the copy didn't fit in the buffer for some reason
				pos -= nchar;
				itemCount = sscanf(&(value[pos]), "%f%n",
								   &temp, &nchar);
				pos += nchar;
			}
			if (itemCount != 1) {	//Just break and return what we have read in so far
				break;
			}
			array.push_back(temp);
		}
	}
	return readsofar;
}
long XMLElement::getLongArray(const long & count, long * array) const {
	const char * value = getValue();
	long readsofar=0;
	if ((array != NULL)&&(value!=NULL)) {
		long pos=0;
		int nchar;
		char line[kMaxCopyBuffer+1];
		for (; readsofar<count; readsofar++) {
			nchar = 0;
			int itemCount = 0;
			while ((value[pos] == ' ')&&(value[pos]!='\0')) pos++;
			while ((value[pos] != ' ')&&(value[pos]!='\0')&&(nchar<kMaxCopyBuffer)) {
				line[nchar] = value[pos];
				nchar++;
				pos++;
			}
			line[nchar] = '\0';
			if (nchar < kMaxCopyBuffer) {
				itemCount = sscanf(line, "%ld", &(array[readsofar]));
			} else {
				// The following should be equivelent but is slow for very large strings
				// Switch to this code if the copy didn't fit in the buffer for some reason
				pos -= nchar;
				itemCount = sscanf(&(value[pos]), "%ld%n",
								   &(array[readsofar]), &nchar);
				pos += nchar;
			}
			if (itemCount != 1) {	//Just break and return what we have read in so far
				break;
			}
		}
	}
	return readsofar;
}

long XMLElement::getLongArray(const long & numExpected, std::vector<long> & array) {
	const char * value = getValue();
	long readsofar=0;
	long temp;
	if (value!=NULL) {
		long pos=0;
		int nchar;
		char line[kMaxCopyBuffer+1];
		for (; readsofar<numExpected; readsofar++) {
			nchar = 0;
			int itemCount = 0;
			while ((value[pos] == ' ')&&(value[pos]!='\0')) pos++;
			while ((value[pos] != ' ')&&(value[pos]!='\0')&&(nchar<kMaxCopyBuffer)) {
				line[nchar] = value[pos];
				nchar++;
				pos++;
			}
			line[nchar] = '\0';
			if (nchar < kMaxCopyBuffer) {
				itemCount = sscanf(line, "%ld", &temp);
			} else {
				// The following should be equivelent but is slow for very large strings
				// Switch to this code if the copy didn't fit in the buffer for some reason
				pos -= nchar;
				itemCount = sscanf(&(value[pos]), "%ld%n",
								   &(array[readsofar]), &nchar);
				pos += nchar;
			}
			if (itemCount == 1) {
				array.push_back(temp);
			} else {	//Just break and return what we have read in so far
				break;
			}
		}
	}
	return readsofar;
}
void XMLElement::addAttribute(const char * n, const long & v) {
	std::ostringstream bf;
	bf << v;
	addAttribute(n, bf.str().c_str());
}
void XMLElement::addFloatAttribute(const char * n, const float & v) {
	std::ostringstream bf;
	bf << v;
	addAttribute(n, bf.str().c_str());
}
void XMLElement::addBoolAttribute(const char * attrName, bool myValue) {
	if (myValue)
		addAttribute(attrName, trueXML);
	else
		addAttribute(attrName, falseXML);
}
inline constexpr char WXRECT_X_XML[] = "x";
inline constexpr char WXRECT_Y_XML[] = "y";
inline constexpr char WXRECT_WIDTH_XML[] = "width";
inline constexpr char WXRECT_HEIGHT_XML[] = "height";
void XMLElement::addRectAttribute(const WindowRect & v) {
	//Add the components of the wxRect as attributes if they are a non-default value
	if (v.x != -1) {
		std::ostringstream bf;
		bf << v.x;
		addAttribute(WXRECT_X_XML, bf.str().c_str());
	}
	if (v.y != -1) {
		std::ostringstream bf;
		bf << v.y;
		addAttribute(WXRECT_Y_XML, bf.str().c_str());
	}
	if (v.width != -1) {
		std::ostringstream bf;
		bf << v.width;
		addAttribute(WXRECT_WIDTH_XML, bf.str().c_str());
	}
	if (v.height != -1) {
		std::ostringstream bf;
		bf << v.height;
		addAttribute(WXRECT_HEIGHT_XML, bf.str().c_str());
	}
}
void XMLElement::getRectAttribute(WindowRect & v) const {
	long temp;
	if (getAttributeValue(WXRECT_X_XML, temp)) {
		v.x = (int) temp;
	}
	if (getAttributeValue(WXRECT_Y_XML, temp)) {
		v.y = (int) temp;
	}
	if (getAttributeValue(WXRECT_WIDTH_XML, temp)) {
		if (temp > 0) v.width = (int) temp;
	}
	if (getAttributeValue(WXRECT_HEIGHT_XML, temp)) {
		if (temp > 0) v.height = (int) temp;
	}
}
void XMLElement::addAttribute(const char * n, const char * v) {
#ifdef UseXERCESC
	if (xElement != NULL) {
#if (XERCES_VERSION_MAJOR > 1)
		XMLCh * xname = XMLString::transcode(n);
		XMLCh * xvalue = XMLString::transcode(v);
		xElement->setAttribute(xname, xvalue);
#if (XERCES_VERSION_MINOR > 1)
		XMLString::release(&xname);
		XMLString::release(&xvalue);
#else
		delete xname;
		delete xvalue;
#endif
#else
		xElement.setAttribute(n, v);
#endif
	} else
#endif
	{
		addAttributeLocal(n, v);
	}
}
void XMLElement::prependChild(std::unique_ptr<XMLElement> child) {
	child->nextChild = children.empty() ? NULL : children.front().get();
	children.insert(children.begin(), std::move(child));
#ifdef UseXERCESC
	XMLElement * c = children.front().get();
	if (xElement != NULL) {	//prepend the element in the DOM tree
		XMLElement * oldFirst = c->getNextChild();
#if (XERCES_VERSION_MAJOR > 1)
		DOMElement * d = c->getDOMElement();
		if(oldFirst != NULL)
		{
			DOMElement * oldFirstDOM = oldFirst->getDOMElement();
			xElement->insertBefore(d,oldFirstDOM);
		}
		else
		{
			xElement->appendChild(d);
		}
#else
		const DOM_Element d = c->getDOMElement();
		if(oldFirst != NULL)
		{
			DOM_Element  oldFirstDOM = oldFirst->getDOMElement();
			xElement.insertBefore(d,oldFirstDOM);
		}
		else
		{
			xElement.appendChild(d);
		}
#endif
	}
#endif
}

	
void XMLElement::appendChild(std::unique_ptr<XMLElement> child) {
	XMLElement * c = child.get();
	linkChild(std::move(child));
#ifdef UseXERCESC
	if (xElement != NULL) {	//append the element in the DOM tree
#if (XERCES_VERSION_MAJOR > 1)
		DOMElement * d = c->getDOMElement();
		xElement->appendChild(d);
#else
		const DOM_Element d = c->getDOMElement();
		xElement.appendChild(d);
#endif
	}
#else
	(void) c;
#endif
}

XMLElementList * XMLElement::getChildren(void) {
	std::vector<XMLElement *> list;
	list.reserve(children.size());
	for (const auto & child : children) list.push_back(child.get());
	return new XMLElementList(std::move(list));	// handed to the caller, who deletes it
}

XMLElementList * XMLElement::getElementsByName(const char * myName) const {
	std::vector<XMLElement *> list;
	for (const auto & child : children) {
		if (child->isName(myName)) list.push_back(child.get());
	}
	return new XMLElementList(std::move(list));	// handed to the caller, who deletes it
}

int XMLElement::getElementCount(const char * myName) const {
	int count = 0;
	for (const auto & child : children) {
		if (child->isName(myName)) count++;
	}
	return count;
}

void XMLElement::ParseNamespaceTags(std::vector<std::string> & /*tagNames*/, std::vector<int> & /*tagIds*/) {
//	int numLocalTags = 0;	//keep track of ids defined in this element as
							//they must be removed before exiting
		//Search for namespace definition attributes first
}

void XMLElement::StripNamespaceTags(void) {
	::StripNamespaceTag(name);
	for (const auto & a : attributes) a->StripNameSpaceTag();
	for (const auto & child : children) child->StripNamespaceTags();
}

std::ostream & operator << (std::ostream & target, const XMLElement & toWrite) {
#ifdef UseXERCESC
	if (toWrite.getDOMElement() != NULL) {
		target << toWrite.getDOMElement();
		return target;
	}
#endif
	target << "<" << toWrite.getName();
	XMLAttribute * a = toWrite.getFirstAttribute();
	while (a != NULL) {
		target << " " << *a;
		a = a->getNextAttribute();
	}
	if (toWrite.hasChildren()) {
		target << ">";
		//put in a line feed to make it a little more readable
		target << std::endl;

		XMLElement * e = toWrite.getFirstChild();
		while (e != NULL) {
			target << *e;
			e = e->getNextChild();
		}
		target << "</" << toWrite.getName() << ">";
//	} else if (toWrite.getValue() != NULL) {
	} else {	//canonicalization requires no short empty tags
//**** need to filter and escape special characters
//		target << ">" << toWrite.getValue()
//			<< "<" << toWrite.getValue() << "/>";
		target << ">";
		if (toWrite.getValue() != NULL) {
			const char * value = toWrite.getValue();
			size_t len = strlen(value);
			for (size_t i=0; i<len; i++) {
				switch (value[i]) {
					case '&':
						target << "&amp;";
					break;
					case '<':
						target << "&lt;";
					break;
					case '>':
						target << "&gt;";
					break;
					case 13: //0xD line feeds
						target << "&#xD;";
					break;
					default:
						target << value[i];
				}
			}
//			target << toWrite.getValue();
		}
		target << "</" << toWrite.getName() << ">";
//	} else{
//		target << "/>";
	}
		//put in a line feed to make it a little more readable
	target << std::endl;
	return target;
}

XMLElementList::XMLElementList(std::vector<XMLElement *> list) : elements(std::move(list)) {
}

XMLElement * XMLElementList::item(const int & index) const {
	XMLElement * result = NULL;
	if ((index >= 0) && (index < length())) {
		result = elements[index];
	}
	return result;
}

//Call to strip off a leading namespace qualifier
void StripNamespaceTag(std::string & name) {
	const size_t colon = name.find(':');
	if (colon != std::string::npos) name.erase(0, colon + 1);
}
