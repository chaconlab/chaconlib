#ifndef CHACONLIB_CLI_CMDLINE_H
#define CHACONLIB_CLI_CMDLINE_H
/*
 * chacon::CmdLine: the command line of every chaconlab program, on top of an
 * unmodified TCLAP 1.6 (third_party/tclap, see cmake/Dependencies.cmake).
 *
 * Every program builds one with its name, a one-line description and its
 * version, so that all of them answer the same way:
 *
 *     chacon::CmdLine cmd("imode", "iMODE: Internal coordinates normal MODE analysis tool.", "1.20");
 *     ...                    // cmd.add(...) the program's arguments
 *     cmd.parse(argc, argv); // -h/--help and -v/--version print and exit(0)
 *
 *     $ imode --version
 *     imode  version: 1.20
 *
 * The name passed here is the one printed, whatever argv[0] is (a path, a
 * symlink, the _gcc/_intel suffix of the build). An empty name or version is a
 * programming error and stops the program before parsing.
 *
 * It replaces the lab's modified copy of TCLAP 1.0.5 (the former cmdl/) and
 * keeps what that copy changed, through TCLAP's own extension points:
 *   - "-v" as the short form of --version (TCLAP has --version only)
 *   - usage text: required arguments first, and "(required)" after the
 *     description instead of before it
 *   - a parse error prints the brief usage and exits with status 1
 *
 * Arguments are the plain TCLAP classes (ValueArg, SwitchArg, ...). TCLAP 1.6
 * needs C++20, which the chacon::cli target requests for its users.
 */
#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <list>
#include <string>
#include <vector>

#include <tclap/CmdLine.h>

namespace chacon {

// Help, version and error output in the format the programs have always used.
class UsageOutput : public TCLAP::StdOutput
{
public:
	void usage(TCLAP::CmdLineInterface& cmd) override
	{
		std::cout << std::endl << "USAGE: " << std::endl << std::endl;
		printShort(cmd);
		std::cout << std::endl << std::endl << "Where: " << std::endl << std::endl;
		printLong(cmd);
		std::cout << std::endl;
	}

	void version(TCLAP::CmdLineInterface& cmd) override
	{
		std::cout << std::endl << cmd.getProgramName() << "  version: "
		          << cmd.getVersion() << std::endl << std::endl;
	}

	void failure(TCLAP::CmdLineInterface& cmd, TCLAP::ArgException& e) override
	{
		std::cerr << "PARSE ERROR: " << e.argId() << std::endl
		          << "             " << e.error() << std::endl << std::endl
		          << "Brief USAGE: " << std::endl;
		printShort(cmd); // to stdout, as these programs have always done
		std::cerr << std::endl << "For complete USAGE and HELP type: "
		          << std::endl << "   " << cmd.getProgramName() << " --help"
		          << std::endl << std::endl;
		throw TCLAP::ExitException(1);
	}

private:
	// Every argument in display order: the required ones first, each group in
	// the order TCLAP keeps them (the last one added first).
	static std::vector<TCLAP::Arg*> ordered(TCLAP::CmdLineInterface& cmd)
	{
		const std::list<TCLAP::Arg*> all = cmd.getArgList();
		std::vector<TCLAP::Arg*> out;
		for (int required = 1; required >= 0; --required)
			for (TCLAP::Arg* arg : all)
				if (arg->isRequired() == (required == 1))
					out.push_back(arg);
		return out;
	}

	// "prog  <required> [-o <x>] ..." wrapped at 75 columns.
	static void printShort(TCLAP::CmdLineInterface& cmd)
	{
		const std::string name = cmd.getProgramName();
		std::string s = name + " ";
		for (TCLAP::Arg* arg : ordered(cmd))
			s += " " + shortID(*arg);
		const int offset = static_cast<int>(name.length()) + 2;
		wrap(std::cout, s, 75, 3, offset > 75/2 ? 75/2 : offset);
	}

	// One entry per argument: its long form, then the description with
	// "(required)" at the end.
	static void printLong(TCLAP::CmdLineInterface& cmd)
	{
		for (TCLAP::Arg* arg : ordered(cmd))
		{
			std::string text = " " + arg->getDescription(false) + " ";
			if (arg->isRequired())
				text += "(required)  ";
			wrap(std::cout, longID(*arg), 75, 3, 3);
			wrap(std::cout, text, 75, 5, 0);
			std::cout << std::endl;
		}
		std::cout << std::endl;
		wrap(std::cout, cmd.getMessage(), 75, 3, 0);
	}

	// TCLAP 1.6 writes an argument's usage differently from 1.2.5: the
	// brackets of an optional argument moved from Arg::shortID() to the output
	// class, and an unlabeled argument is shown by its name instead of
	// "<type>". The two functions below rebuild the 1.2.5 form from what 1.6
	// gives, so that --help reads as it always has.

	// An unlabeled (positional) argument has no "-x"/"--name" form.
	static bool positional(TCLAP::Arg& arg)
	{
		return arg.getFlag().empty() && arg.shortID().rfind(TCLAP::Arg::nameStartString(), 0) != 0
		       && arg.shortID() != TCLAP::Arg::flagStartString() + TCLAP::Arg::ignoreNameString();
	}

	// "<type>" taken from 1.6's longID() of a positional argument,
	// "name <type>" or "name (accepted multiple times) <type>".
	static std::string typeOf(TCLAP::Arg& arg)
	{
		const std::string id = arg.longID();
		const size_t open = id.rfind('<');
		return open == std::string::npos ? "<" + arg.getName() + ">" : id.substr(open);
	}

	// 1.2.5 shortID(): "-o <x>" in brackets when optional (before the " ..." of
	// a repeatable one); "<type>" for a positional argument.
	static std::string shortID(TCLAP::Arg& arg)
	{
		const bool many = arg.acceptsMultipleValues();
		if (positional(arg))
			return typeOf(arg) + (many ? " ..." : "");
		std::string id = arg.shortID();
		const std::string dots = " ...";
		const bool dotted = id.size() > dots.size() && id.compare(id.size() - dots.size(), dots.size(), dots) == 0;
		if (dotted)
			id.erase(id.size() - dots.size());
		if (!arg.isRequired())
			id = "[" + id + "]";
		return dotted ? id + dots : id;
	}

	// 1.2.5 longID(): unchanged for a labeled argument; "<type>" (and
	// "  (accepted multiple times)") for a positional one.
	static std::string longID(TCLAP::Arg& arg)
	{
		if (!positional(arg))
			return arg.longID();
		return typeOf(arg) + (arg.acceptsMultipleValues() ? "  (accepted multiple times)" : "");
	}

	// TCLAP 1.2.5's StdOutput::spacePrint(), kept as it was (MIT, see
	// third_party/tclap/COPYING): 1.6 wraps lines and embedded newlines in a
	// different way. Prints s indented by indentSpaces, wrapped at maxWidth, the
	// lines after the first indented secondLineOffset more.
	static void wrap(std::ostream& os, const std::string& s, int maxWidth,
	                 int indentSpaces, int secondLineOffset)
	{
		const int len = static_cast<int>(s.length());
		if (len + indentSpaces <= maxWidth || maxWidth <= 0)
		{
			os << std::string(static_cast<size_t>(indentSpaces), ' ') << s << std::endl;
			return;
		}
		int allowedLen = maxWidth - indentSpaces;
		int start = 0;
		while (start < len)
		{
			int stringLen = std::min<int>(len - start, allowedLen);
			// do not end in the middle of a word
			if (stringLen == allowedLen)
				while (stringLen >= 0 && s[stringLen+start] != ' ' &&
				       s[stringLen+start] != ',' && s[stringLen+start] != '|')
					stringLen--;
			// a word longer than the line is split where the line ends
			if (stringLen <= 0)
				stringLen = allowedLen;
			// an embedded newline ends the line
			for (int i = 0; i < stringLen; i++)
				if (s[start+i] == '\n')
					stringLen = i+1;
			os << std::string(static_cast<size_t>(indentSpaces), ' ');
			if (start == 0)
			{
				indentSpaces += secondLineOffset;
				allowedLen -= secondLineOffset;
			}
			os << s.substr(static_cast<size_t>(start), static_cast<size_t>(stringLen)) << std::endl;
			// do not start a line with a space
			while (s[stringLen+start] == ' ' && start < len)
				start++;
			start += stringLen;
		}
	}
};

class CmdLine : public TCLAP::CmdLine
{
public:
	// name: printed in the usage and --version output; message: one-line
	// description shown at the end of --help; version: the program's version.
	CmdLine(const std::string& name, const std::string& message, const std::string& version)
	: TCLAP::CmdLine(message, ' ', version, false), _name(name)
	{
		if (name.empty() || version.empty())
		{
			std::cerr << "chacon::CmdLine: every program needs a name and a version" << std::endl;
			std::exit(2);
		}
		setOutput(&_usage);
		_progName = name;

		// TCLAP's own --version has no short form, so both switches are added
		// here instead of by the base class (help=false above).
		addSwitch("h", "help", "Displays usage information and exits.",
		          new TCLAP::HelpVisitor(this, &_output));
		addSwitch("v", "version", "Displays version information and exits.",
		          new TCLAP::VersionVisitor(this, &_output));
		// The base class already added --ignore_rest; keep it listed before these two.
		_argList.splice(_argList.begin(), _argList, --_argList.end());
	}

	// Parses argv; -h, -v and parse errors print and exit. argv[0] is replaced
	// by the program's name, which TCLAP would otherwise take from the path.
	void parse(int argc, const char* const* argv) override
	{
		std::vector<std::string> args(argv, argv + argc);
		if (!args.empty())
			args[0] = _name;
		TCLAP::CmdLine::parse(args);
	}

private:
	// A switch owned by this object: TCLAP deletes it, and its visitor, on exit.
	void addSwitch(const char* flag, const char* name, const char* description,
	               TCLAP::Visitor* visitor)
	{
		TCLAP::SwitchArg* arg = new TCLAP::SwitchArg(flag, name, description, false, visitor);
		add(arg);
		_deleteOnExit(arg);
		_deleteOnExit(visitor);
	}

	std::string _name;
	UsageOutput _usage;
};

} // namespace chacon
#endif
