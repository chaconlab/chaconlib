#ifndef CHACONLIB_CLI_CMDLINE_H
#define CHACONLIB_CLI_CMDLINE_H
/*
 * chacon::CmdLine: the command line of the chaconlab programs, on top of an
 * unmodified TCLAP (see cmake/Dependencies.cmake).
 *
 * It replaces the lab's modified copy of TCLAP 1.0.5 (the former cmdl/) and
 * keeps what that copy changed, through TCLAP's own extension points:
 *   - constructor (program name, message, version); the name given there is the
 *     one printed, whatever argv[0] is
 *   - "-v" as the short form of --version
 *   - usage text: required arguments first, and "(required)" after the
 *     description instead of before it
 *
 * Arguments are the plain TCLAP classes (ValueArg, SwitchArg, ...). Groups made
 * with xorAdd() work, but the usage text lists them as separate arguments: no
 * program uses them. Written in
 * C++98 because some programs are compiled with -std=gnu++98.
 */
#include <iostream>
#include <list>
#include <string>
#include <vector>

#include <tclap/CmdLine.h>

namespace chacon {

class UsageOutput : public TCLAP::StdOutput
{
public:
	virtual void usage(TCLAP::CmdLineInterface& cmd)
	{
		std::cout << std::endl << "USAGE: " << std::endl << std::endl;
		printShort(cmd);
		std::cout << std::endl << std::endl << "Where: " << std::endl << std::endl;
		printLong(cmd);
		std::cout << std::endl;
	}

	virtual void failure(TCLAP::CmdLineInterface& cmd, TCLAP::ArgException& e)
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
	// Every argument in display order: required ones first.
	static std::vector<TCLAP::Arg*> ordered(TCLAP::CmdLineInterface& cmd)
	{
		const std::list<TCLAP::Arg*>& all = cmd.getArgList();
		std::vector<TCLAP::Arg*> out;
		for (int required = 1; required >= 0; --required)
			for (TCLAP::ArgListIterator it = all.begin(); it != all.end(); ++it)
				if ((*it)->isRequired() == (required == 1))
					out.push_back(*it);
		return out;
	}

	void printShort(TCLAP::CmdLineInterface& cmd) const
	{
		const std::string name = cmd.getProgramName();
		const std::vector<TCLAP::Arg*> args = ordered(cmd);
		std::string s = name + " ";
		for (size_t i = 0; i < args.size(); ++i)
			s += " " + args[i]->shortID();
		const int offset = static_cast<int>(name.length()) + 2;
		spacePrint(std::cout, s, 75, 3, offset > 75/2 ? 75/2 : offset);
	}

	void printLong(TCLAP::CmdLineInterface& cmd) const
	{
		const std::string mark = "(required)  "; // TCLAP puts it before the description
		const std::vector<TCLAP::Arg*> args = ordered(cmd);
		for (size_t i = 0; i < args.size(); ++i)
		{
			std::string text = args[i]->getDescription();
			if (text.compare(0, mark.length(), mark) == 0 && args[i]->isRequired())
				text = " " + text.substr(mark.length()) + " " + mark;
			else
				text = " " + text + " ";
			spacePrint(std::cout, args[i]->longID(), 75, 3, 3);
			spacePrint(std::cout, text, 75, 5, 0);
			std::cout << std::endl;
		}
		std::cout << std::endl;
		spacePrint(std::cout, cmd.getMessage(), 75, 3, 0);
	}
};

class CmdLine : public TCLAP::CmdLine
{
public:
	CmdLine(const std::string& name, const std::string& message,
	        const std::string& version = "none")
	: TCLAP::CmdLine(message, ' ', version, false), _name(name)
	{
		setOutput(&_usage);
		_progName = name;

		// TCLAP's own --version has no short form, so both switches are added here.
		addSwitch("h", "help", "Displays usage information and exits.",
		          new TCLAP::HelpVisitor(this, &_output));
		addSwitch("v", "version", "Displays version information and exits.",
		          new TCLAP::VersionVisitor(this, &_output));
		// The base class already added --ignore_rest; keep it listed before these two.
		_argList.splice(_argList.begin(), _argList, --_argList.end());
	}

	void parse(int argc, const char* const* argv)
	{
		std::vector<std::string> args(argv, argv + argc);
		if (!args.empty())
			args[0] = _name; // TCLAP takes the program name from here
		TCLAP::CmdLine::parse(args);
	}

private:
	void addSwitch(const char* flag, const char* name, const char* description,
	               TCLAP::Visitor* visitor)
	{
		TCLAP::SwitchArg* arg = new TCLAP::SwitchArg(flag, name, description, false, visitor);
		add(arg);
		deleteOnExit(arg);
		deleteOnExit(visitor);
	}

	std::string _name;
	UsageOutput _usage;
};

} // namespace chacon
#endif
