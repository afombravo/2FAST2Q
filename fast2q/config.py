"""Command-line and graphical configuration for 2FAST2Q."""
import argparse
import datetime
import os
import sys

import psutil
from colorama import Fore
import importlib.resources as resources

from .errors import Fast2QError
from .inputs import path_finder
from .reporting import colourful_errors
from .sequence import seq2bin

version = "3.0.0"


def phred_failing_characters(threshold):
    """
    Quality characters (Sanger / Illumina 1.8+, ASCII offset 33) of bases scoring
    below `threshold`. A base with exactly the threshold score passes.
    """
    return {chr(33 + score) for score in range(max(0, int(threshold)))}


def inputs_handler():
    """Collect the parameters from the graphical interface and convert them to their types."""

    parameters = inputs_initializer()

    try:
        parameters["seq_files"]
        parameters["out"]
        if "Extractor" not in parameters['Running Mode']:
            parameters["feature"]  # a guide CSV is only needed in Counter mode
        else:
            parameters.setdefault("feature", None)
        length_value = parameters.get("length", "Auto")
        if str(length_value).strip().lower() in ("", "auto", "none"):
            parameters["length"] = None
        else:
            parameters["length"] = int(length_value)
        parameters["miss"] = int(parameters["miss"])
        parameters["phred"] = int(parameters["phred"])

        # Values come from the "Search Features" or "Variable length feature?" pop-ups when
        # they were opened; anything not entered there keeps its default.
        for key, default in (("start", "0"), ("upstream", None), ("downstream", None),
                             ("miss_search_up", 0), ("miss_search_down", 0), ("qual_up", 30), ("qual_down", 30)):
            parameters.setdefault(key, default)
        for key in ("miss_search_up", "miss_search_down", "qual_up", "qual_down"):
            parameters[key] = int(parameters[key])

    except Exception:
        colourful_errors("FATAL", "Please confirm you have provided the correct parameters in the right format.\n")
        sys.exit(1)

    if parameters['Delete intermediary files'] == "Yes":
        parameters['delete'] = True
    else:
        parameters['delete'] = False

    if parameters['Progress bar'] == "Yes":
        parameters['Progress bar'] = True
    else:
        parameters['Progress bar'] = False

    if parameters['upstream'] == "None":
        parameters['upstream'] = None

    if parameters['downstream'] == "None":
        parameters['downstream'] = None

    if "Extractor" in parameters['Running Mode']:
        parameters['Running Mode'] = "EC"
    else:
        parameters['Running Mode'] = "C"

    parameters["cmd"] = False
    parameters["test_mode"] = False
    parameters['cpu'] = False

    return parameters


def inputs_initializer():
    """Show the graphical interface and return the raw parameter values entered."""

    use_command_line = ("Use the command line instead: `2fast2q -c` counts every FASTQ in the current folder "
                        "with all defaults; see `2fast2q -h` for the options.")
    try:
        from tkinter import Entry, LabelFrame, Button, Label, Tk, TclError, filedialog, StringVar, OptionMenu, Toplevel, DISABLED, NORMAL
    except ImportError:
        raise Fast2QError("The graphical interface needs tkinter, which is not installed with this Python. "
                          + use_command_line) from None

    def restart():
        root.quit()
        root.destroy()
        parameters.clear()
        parameters.update(inputs_initializer())  # this call returns `parameters`: keep the new window's values

    def submit():
        for arg in temporary:
            if isinstance(temporary[arg], Entry):
                value = temporary[arg].get()
                if ("Use the Browse button to navigate, or paste a link" not in value) and (value != ""):
                    parameters[arg] = value
            elif isinstance(temporary[arg], StringVar):
                parameters[arg] = temporary[arg].get()
        root.quit()
        root.destroy()

    def directory(column, row, parameter, frame):
        filename = filedialog.askdirectory(title="Select a folder")
        filing_parser(column, row, filename, parameter, frame)

    def file(column, row, parameter, frame):
        filename = filedialog.askopenfilename(title="Select a file", filetypes=(("CSV files", "*.csv"), ("all files", "*.*")))
        filing_parser(column, row, filename, parameter, frame)

    def filing_parser(column, row, filename, parameter, frame):
        place = Entry(frame, borderwidth=5, width=50)
        place.grid(row=row, column=column + 1)
        place.insert(0, filename)
        parameters[parameter] = filename

    def browsing(keyword, inputs, placeholder="Use the Browse button to navigate, or paste a link"):
        title1, title2, row, column, function = inputs
        frame = LabelFrame(root, text=title1, padx=5, pady=5)
        frame.grid(row=row, column=column, columnspan=2)
        button = Button(frame, text=title2, command=lambda: function(column, row, keyword, frame))
        button.grid(column=column, row=row)
        button_place = Entry(frame, borderwidth=5, width=50)
        button_place.grid(row=row, column=column + 1, columnspan=2)
        button_place.insert(0, placeholder)
        temporary[keyword] = button_place

    def write_menu(keyword, inputs):
        title, row, column, default = inputs
        start = Entry(root, width=25, borderwidth=5)
        start.grid(row=row, column=column + 1, padx=5, pady=2)
        start.insert(0, default)
        placeholder(row, column, title, 10, 1)
        temporary[keyword] = start
        return start  # Return the Entry widget for reference

    def dropdown(keyword, inputs, command=None):
        default, option, row, column = inputs
        variable = StringVar()
        variable.set(default)
        placeholder(row, column, keyword, 10, 1)
        options = [default] + (option if isinstance(option, list) else [option])
        drop = OptionMenu(root, variable, *options, command=command)
        drop.grid(column=column + 1, row=row)
        temporary[keyword] = variable
        return variable  # Return the variable for tracing if needed

    def button_click(row, column, title, function):
        button_ok = Button(root, text=title, padx=5, pady=2, width=15, command=function)
        button_ok.grid(row=row, column=column, columnspan=1)

    def placeholder(row, column, title, padx, pady):
        label = Label(root, text=title)
        label.grid(row=row, column=column, padx=padx, pady=pady)
        return label

    # Callback function to enable/disable "Feature length" Entry widget
    def variable_length_callback(*args):
        value = args[0]
        if value == 'Yes':
            length_entry.config(state=DISABLED)
            variable_len_popup()
        else:
            length_entry.config(state=NORMAL)

    # Variable length feature popup
    def variable_len_popup():
        variable_window = Toplevel(root)
        variable_window.title("Variable Length Options")
        variable_window.minsize(300, 200)

        input_labels = {
            "upstream": ["Upstream search sequence", "None"],
            "downstream": ["Downstream search sequence", "None"],
            "miss_search_up": ["Mismatches in the upstream sequence", "0"],
            "miss_search_down": ["Mismatches in the downstream sequence", "0"],
            "qual_up": ["Minimal upstream sequence Phred-score", "30"],
            "qual_down": ["Minimal downstream sequence Phred-score", "30"],
        }

        for i, (key, (label_text, default_value)) in enumerate(input_labels.items()):
            Label(variable_window, text=label_text).grid(row=i, column=0, padx=10, pady=5)
            var = StringVar()
            entry = Entry(variable_window, width=25, textvariable=var)
            entry.grid(row=i, column=1, padx=10, pady=5)
            var.set(default_value)
            temporary[key] = var

        Button(variable_window, text="Submit", command=variable_window.destroy).grid(row=len(input_labels), column=0, columnspan=2, pady=10)

    def create_second_menu():
        var = StringVar()
        var.set("No")
        placeholder(7, 0, "Variable length feature?", 10, 1)
        OptionMenu(root, var, "No", "Yes", command=variable_length_callback).grid(column=1, row=7)
        temporary['Variable length feature?'] = var

    # Callback function to trigger "Search Features" popup
    def search_features_callback(*args):
        value = temporary['Search Features'].get()
        if value == 'Custom':
            search_features_popup()

    # Popup for Search Features
    def search_features_popup():
        search_window = Toplevel(root)
        search_window.title("Search Features")
        search_window.minsize(400, 300)

        search_features = {
            "start": ["Feature start position in the read", 0],
            "upstream": ["Upstream search sequence", "None"],
            "downstream": ["Downstream search sequence", "None"],
            "miss_search_up": ["Mismatches in the upstream sequence", 0],
            "miss_search_down": ["Mismatches in the downstream sequence", 0],
            "qual_up": ["Minimal upstream sequence Phred-score", 30],
            "qual_down": ["Minimal downstream sequence Phred-score", 30],
        }

        for i, (key, (label_text, default_value)) in enumerate(search_features.items()):
            Label(search_window, text=label_text).grid(row=i, column=0, padx=10, pady=5)
            var = StringVar()
            entry = Entry(search_window, width=25, textvariable=var)
            entry.grid(row=i, column=1, padx=10, pady=5)
            var.set(default_value)
            temporary[key] = var

        Button(search_window, text="Submit", command=search_window.destroy).grid(row=len(search_features), column=0, columnspan=2, pady=10)

    # Create Search Features OptionMenu
    def create_search_features_menu():
        var = StringVar()
        var.set("Default")
        placeholder(10, 0, "Search Features Options", 10, 1)
        OptionMenu(root, var, "Default", "Custom", command=search_features_callback).grid(column=1, row=10)
        temporary['Search Features'] = var

    ####

    try:
        root = Tk()
    except TclError:
        raise Fast2QError("The graphical interface needs a display, and none was found (e.g. on a server or "
                          "in a container). " + use_command_line) from None
    root.title("2FAST2Q Input Parameters Window")
    parameters, temporary = {}, {}

    browsing_inputs = {
        "seq_files": ["Path to the .fastq(.gz) files folder", "Browse", 1, 0, directory],
        "feature": ["Path to the features .csv file", "Browse", 2, 0, file],
        "out": ["Path to the output folder", "Browse", 3, 0, directory]
    }

    default_inputs = {
        "out_file_name": ["Output File Name", 4, 0, "compiled"],
        "length": ["Feature length (Auto in Counter mode)", 8, 0, "Auto"],
        "miss": ["Allowed mismatches in features", 5, 0, 0],
        "phred": ["Minimal feature Phred-score in features", 6, 0, 30]}

    dropdown_options = {
        "Running Mode": ["Counter", "Extractor + Counter", 9, 0],
        "Progress bar": ["Yes", "No", 11, 0],
        "Delete intermediary files": ["Yes", "No", 12, 0]
    }

    # Dropdown for variable length feature
    create_second_menu()
    create_search_features_menu()

    # Generating the dropdown browsing buttons
    for arg in dropdown_options:
        dropdown(arg, dropdown_options[arg])

    # Generating the file/folder browsing buttons
    [browsing(arg, browsing_inputs[arg]) for arg in browsing_inputs]

    # Generating the input parameter buttons
    length_entry = None  # Initialize variable to hold reference to "length" Entry widget
    for arg in default_inputs:
        entry = write_menu(arg, default_inputs[arg])
        if arg == "length":
            length_entry = entry  # Save reference to "length" Entry widget

    placeholder(0, 1, "", 0, 0)
    button_click(15, 0, "OK", submit)
    button_click(15, 1, "Reset", restart)

    # Size the window to its contents (fonts differ between systems) and never smaller.
    root.update_idletasks()
    root.minsize(root.winfo_reqwidth(), root.winfo_reqheight())

    root.mainloop()

    return parameters


def _whole_number(value, option):
    try:
        return int(value)
    except (TypeError, ValueError):
        raise Fast2QError(f"{option} must be a whole number, not {value!r}.") from None


def validate_options(param):
    """
    Check the extraction and matching options before anything is run or written, and
    normalise the delimiters (upper case, no spaces; an empty field means no delimiter).
    Problems raise Fast2QError with a message naming the option.
    """
    for key in ("upstream", "downstream"):
        value = param.get(key)
        if value is None:
            continue
        parts = [part.strip().upper() for part in str(value).split(",")]
        if not any(parts):
            param[key] = None
            continue
        for part in parts:
            if not part:
                raise Fast2QError(f"--{key} {value!r} has an empty entry; separate delimiters with ','.")
            try:
                seq2bin(part)
            except ValueError as error:
                raise Fast2QError(f"--{key} {part!r} is not a valid sequence: {error}") from None
        param[key] = ",".join(parts)

    if param.get("upstream") and param.get("downstream"):
        counts = [len(param[key].split(",")) for key in ("upstream", "downstream")]
        if counts[0] != counts[1]:
            raise Fast2QError("Upstream and downstream delimiters must come in pairs, separated by ','. "
                              f"You gave {counts[0]} upstream and {counts[1]} downstream delimiters.")
    elif param.get("upstream") is None and param.get("downstream") is None:
        starts = [_whole_number(part.strip(), "--start") for part in str(param.get("start", "0")).split(",")]
        if min(starts) < 0:
            raise Fast2QError(f"--start cannot be negative: {param['start']!r}.")

    for key, option in (("miss", "--mismatches"), ("miss_search_up", "--upstream-mismatches"),
                        ("miss_search_down", "--downstream-mismatches")):
        if _whole_number(param.get(key, 0), option) < 0:
            raise Fast2QError(f"{option} cannot be negative.")
    if param.get("length") is not None and _whole_number(param["length"], "--length") < 1:
        raise Fast2QError("--length must be at least 1.")
    return param


def initializer(cmd):
    """
    Print the banner, complete the parameters (from the command line, or from the
    graphical interface when `cmd` is None) and print a summary of the run settings.
    """

    print(f"\n {Fore.RED} Welcome to:{Fore.RESET}\n")
    print(f"  {Fore.RED}██████╗{Fore.RESET} ███████╗ █████╗ ███████╗████████╗{Fore.RED}██████╗{Fore.RESET}  ██████╗ ")
    print(f"  {Fore.RED}╚════██╗{Fore.RESET}██╔════╝██╔══██╗██╔════╝╚══██╔══╝{Fore.RED}╚════██╗{Fore.RESET}██╔═══██╗")
    print(f"  {Fore.RED} █████╔╝{Fore.RESET}█████╗  ███████║███████╗   ██║    {Fore.RED}█████╔╝{Fore.RESET}██║   ██║")
    print(f"  {Fore.RED}██╔═══╝ {Fore.RESET}██╔══╝  ██╔══██║╚════██║   ██║   {Fore.RED}██╔═══╝ {Fore.RESET}██║▄▄ ██║")
    print(f"  {Fore.RED}███████╗{Fore.RESET}██║     ██║  ██║███████║   ██║   {Fore.RED}███████╗{Fore.RESET}╚██████╔╝")
    print(f"  {Fore.RED}╚══════╝{Fore.RESET}╚═╝     ╚═╝  ╚═╝╚══════╝   ╚═╝   {Fore.RED}╚══════╝{Fore.RESET} ╚══▀▀═╝ ")

    print(f"\n {Fore.GREEN} Version: {Fore.RESET}{version}")

    param = validate_options(inputs_handler() if cmd is None else cmd)

    if param["test_mode"]:
        colourful_errors("WARNING", "Running test mode!\n")

    if param.get("length") is None and param["Running Mode"] == "EC":
        # Extract and Count has no reference guides from which to infer a length.
        param["length"] = 20

    if param["upstream"] is None or param["downstream"] is None:
        if "Variable length feature?" in param:
            if param["Variable length feature?"] == "Yes":
                raise Fast2QError("Variable length extraction requires both upstream and downstream search sequences.")

    param["version"] = version

    param["quality_set"] = phred_failing_characters(param["phred"])
    param["quality_set_up"] = phred_failing_characters(param["qual_up"])
    param["quality_set_down"] = phred_failing_characters(param["qual_down"])

    current_time = datetime.datetime.now().strftime('%Y_%m_%d_%H_%M_%S')
    param["directory"] = os.path.join(param['out'], f"2FAST2Q_output_{current_time}")

    if psutil.virtual_memory().percent >= 75:
        colourful_errors("WARNING", "Low RAM availability detected, file processing may be slow\n")

    print(f"\n{Fore.YELLOW} -- Parameters -- {Fore.RESET}")

    if param['Running Mode'] == 'C':
        print(f"\n {Fore.GREEN}Mode: {Fore.RESET}count")
        print(f" {Fore.GREEN}Allowed mismatches per alignment: {Fore.RESET}{param['miss']}")

    else:
        print(f"\n {Fore.GREEN}Mode: {Fore.RESET}extract")

    print(f" {Fore.GREEN}Minimal Phred Score per bp >= {Fore.RESET}{param['phred']}")

    if param['upstream'] is not None:
        print(f" {Fore.GREEN}Upstream search sequence: {Fore.RESET}{param['upstream']}")
        print(f" {Fore.GREEN}Mismatches allowed in the upstream search sequence: {Fore.RESET}{param['miss_search_up']}")
        print(f" {Fore.GREEN}Minimal Phred-score in the upstream search sequence: {Fore.RESET}{param['qual_up']}")

    if param['downstream'] is not None:
        print(f" {Fore.GREEN}Downstream search sequence: {Fore.RESET}{param['downstream']}")
        print(f" {Fore.GREEN}Mismatches allowed in the downstream search sequence: {Fore.RESET}{param['miss_search_down']}")
        print(f" {Fore.GREEN}Minimal Phred-score in the downstream search sequence: {Fore.RESET}{param['qual_down']}")

    if (param['upstream'] is None) or (param['downstream'] is None):
        if param.get("length") is None:
            length_description = "inferred from the longest guide component"
        else:
            length_description = f"{param['length']}bp"
        print(f" {Fore.GREEN}Finding features with the following length: {Fore.RESET}{length_description}")

    if (param['upstream'] is None) and (param['downstream'] is None):
        print(f" {Fore.GREEN}Read alignment start position: {Fore.RESET}{param['start']}")

    print(f" {Fore.GREEN}All data will be saved into {Fore.RESET}{param['directory']}")
    print(f"\n{Fore.YELLOW} ---- {Fore.RESET}")

    param["cpu"] = cpu_counter(param)

    return param


# Options of 2FAST2Q <= 2.x, still accepted in 3.x and translated to the new names.
LEGACY_OPTIONS = {
    "--s": "--input", "--g": "--features", "--o": "--output", "--fn": "--name",
    "--mo": "--mode", "--m": "--mismatches", "--ph": "--min-quality",
    "--st": "--start", "--l": "--length", "--us": "--upstream", "--ds": "--downstream",
    "--msu": "--upstream-mismatches", "--msd": "--downstream-mismatches",
    "--qsu": "--upstream-min-quality", "--qsd": "--downstream-min-quality",
    "--cp": "--cpus", "--pb": "--no-progress", "--k": "--keep-intermediate",
}
LEGACY_SWITCHES = {"--pb", "--k"}         # took an optional (ignored) value in 2.x
LEGACY_DROPPED = {"--fs": "2FAST2Q decides automatically whether to split files across CPUs"}
_VALUE_AFTER_IGNORED = LEGACY_SWITCHES | set(LEGACY_DROPPED) | {"-c", "-t", "-v"}  # 2.x allowed e.g. "-c True"
_IGNORED_SWITCH_VALUES = {"true", "false", "yes", "no", "1", "0"}


def translate_legacy_options(argv):
    """
    Translate 2.x-style options (e.g. --s, --g, --m) to their 3.x names.

    Returns (translated argument list, list of "old -> new" notes). --fs is dropped;
    a true/false value written after --pb, --k, -c or --fs is dropped too.
    """
    translated, notes = [], []
    arguments = list(argv)
    position = 0
    while position < len(arguments):
        token = arguments[position]
        option, has_value, value = token.partition("=")
        if option in LEGACY_OPTIONS:
            new = LEGACY_OPTIONS[option]
            notes.append(f"{option} -> {new}")
            translated.append(f"{new}={value}" if has_value and option not in LEGACY_SWITCHES else new)
        elif option in LEGACY_DROPPED:
            if option == "--fs":
                notes.append(f"--fs is ignored ({LEGACY_DROPPED[option]})")
        else:
            translated.append(token)
        if option in _VALUE_AFTER_IGNORED and not has_value \
                and position + 1 < len(arguments) and arguments[position + 1].lower() in _IGNORED_SWITCH_VALUES:
            position += 1
        position += 1
    return translated, notes


def _mode(value):
    mode = value.strip().lower()
    if mode in ("count", "c"):
        return "C"
    if mode in ("extract", "ec"):
        return "EC"
    raise argparse.ArgumentTypeError("use 'count' or 'extract'")


def build_argument_parser():
    parser = argparse.ArgumentParser(
        prog="2fast2q", allow_abbrev=False,
        description="Extract and count sequence features (guides, barcodes, ...) in FASTQ files.",
        epilog="Without any options, the graphical interface opens (use -c to run with all defaults instead). "
               "Options of 2FAST2Q 2.x (e.g. --s, --g, --m) are still accepted and translated to these names.")
    general = parser.add_argument_group("inputs and outputs")
    general.add_argument("-i", "--input", metavar="PATH", help="Folder with the .fastq / .fastq.gz files, or a single file "
                         "(default: the current folder).")
    general.add_argument("-f", "--features", metavar="CSV", help="Feature (guide) CSV file (default: the only .csv in the current "
                         "folder). Not needed with --mode extract.")
    general.add_argument("-o", "--output", metavar="FOLDER", help="Output folder; a timestamped subfolder is created in it "
                         "(default: the current folder).")
    general.add_argument("--name", default="compiled", metavar="NAME", help="Base name of the output files (default: compiled).")
    general.add_argument("--keep-intermediate", action="store_true",
                         help="Keep the intermediate per-sample files (default: deleted).")

    location = parser.add_argument_group("where the feature is in the read")
    location.add_argument("--start", default="0", metavar="POS", help="Start position(s), 0-based; comma-separate several, "
                          "e.g. 0,30 (default: 0).")
    location.add_argument("-l", "--length", type=int, metavar="N", help="Feature length in bases (default: the longest guide; "
                          "20 with --mode extract).")
    location.add_argument("--upstream", metavar="SEQ", help="Upstream delimiter(s): the feature starts right after it.")
    location.add_argument("--downstream", metavar="SEQ", help="Downstream delimiter(s): the feature ends right before it.")
    location.add_argument("--upstream-mismatches", type=int, default=0, metavar="N",
                          help="Mismatches allowed in the upstream delimiter (default: 0).")
    location.add_argument("--downstream-mismatches", type=int, default=0, metavar="N",
                          help="Mismatches allowed in the downstream delimiter (default: 0).")
    location.add_argument("--upstream-min-quality", type=int, default=30, metavar="Q",
                          help="Minimum Phred score of the upstream delimiter bases (default: 30).")
    location.add_argument("--downstream-min-quality", type=int, default=30, metavar="Q",
                          help="Minimum Phred score of the downstream delimiter bases (default: 30).")

    matching = parser.add_argument_group("matching and filtering")
    matching.add_argument("--mode", type=_mode, default="C", metavar="{count,extract}",
                          help="count: count reads per reference feature (default). extract: count every "
                               "extracted sequence, no reference needed.")
    matching.add_argument("-m", "--mismatches", type=int, default=0, metavar="N",
                          help="Mismatches allowed between a read and a feature (default: 0, exact matches).")
    matching.add_argument("-q", "--min-quality", type=int, default=30, metavar="Q",
                          help="Minimum Phred score of every extracted feature base (default: 30; 0 turns it off).")

    running = parser.add_argument_group("running")
    running.add_argument("-c", "--cmd", action="store_true",
                         help="Use the command line even without other options: count every FASTQ in the current "
                              "folder with all defaults (2fast2q without any options opens the GUI).")
    running.add_argument("-p", "--cpus", type=int, metavar="N", help="Worker processes (default: available CPUs minus two).")
    running.add_argument("--no-progress", action="store_true", help="Hide the progress bar.")
    running.add_argument("-t", "--test", action="store_true", help="Run the bundled example data as a self-test.")
    running.add_argument("--check-library", metavar="CSV",
                         help="List feature pairs similar enough to compete for the same reads at --mismatches, "
                              "then exit. No sequencing files are needed.")
    running.add_argument("-v", "--version", action="store_true", help="Print the version and exit.")
    return parser


def input_parser(argv=None):
    """
    Parse the command line. Returns None when the graphical interface should be used
    (2fast2q started without any arguments).
    """
    argv = sys.argv[1:] if argv is None else list(argv)
    if not argv:
        return None

    translated, notes = translate_legacy_options(argv)
    args = build_argument_parser().parse_args(translated)
    if notes:
        colourful_errors("WARNING", "Options of 2FAST2Q 2.x were translated (" + ", ".join(dict.fromkeys(notes))
                         + "). They keep working in 3.x; see `2fast2q -h` for the new names.")

    if args.version:
        print(f"\nVersion: {version}\n")
        sys.exit(0)

    if args.check_library is not None:
        report_library_check(args.check_library, args.mismatches)
        sys.exit(0)

    parameters = {
        "cmd": True,
        "used_cmd": " ".join(translated),
        "test_mode": args.test,
        "out_file_name": args.name,
        "length": args.length,
        "Progress bar": not args.no_progress,
        "start": args.start,
        "phred": args.min_quality,
        "miss": args.mismatches,
        "upstream": args.upstream,
        "downstream": args.downstream,
        "miss_search_up": args.upstream_mismatches,
        "miss_search_down": args.downstream_mismatches,
        "qual_up": args.upstream_min_quality,
        "qual_down": args.downstream_min_quality,
        "Running Mode": args.mode,
        "delete": not args.keep_intermediate,
        "cpu": False if args.cpus is None else args.cpus,
    }

    if args.test:
        data = resources.files("fast2q").joinpath("data")
        parameters["seq_files"] = data.joinpath("example.fastq.gz")
        parameters["feature"] = data.joinpath("D39V_guides.csv")
        parameters["out"] = args.output or os.getcwd()
        return parameters

    parameters["seq_files"] = args.input or os.getcwd()
    parameters["out"] = args.output or os.getcwd()
    parameters["feature"] = args.features
    if args.features is None:
        parameters["feature"] = os.getcwd()
        if parameters["Running Mode"] != "EC":
            csv_files = path_finder(os.getcwd(), ["*.csv"])
            if len(csv_files) > 1:
                raise Fast2QError("There is more than one .csv in the current directory. Give the feature CSV "
                                  "with --features, or keep only one .csv in the directory.")
            if len(csv_files) == 1:
                parameters["feature"] = csv_files[0][0]
    return parameters


def mark_differences(sequence_a, sequence_b):
    """
    Write the positions where two equal-length guides differ in lowercase in both
    (e.g. GGATGcATT / GGATGgATT). Guides of different lengths are returned unchanged.
    """
    if len(sequence_a) != len(sequence_b):
        return sequence_a, sequence_b
    marked_a, marked_b = [], []
    for base_a, base_b in zip(sequence_a, sequence_b):
        differs = base_a != base_b or base_a == "N"  # N always counts as a mismatch
        marked_a.append(base_a.lower() if differs else base_a)
        marked_b.append(base_b.lower() if differs else base_b)
    return "".join(marked_a), "".join(marked_b)


def report_library_check(guides, mismatches):
    """
    Print the guide pairs that compete for reads at `mismatches` (see fast2q.check_library):
    summary lines (on stderr), then the table (on stdout: aligned on screen, tab-separated
    when redirected to a file).
    """
    import contextlib
    import warnings
    from .api import RISK_TIE, RISK_WRONG_GUIDE, check_library  # imported here: fast2q.api imports this module

    # Messages go to stderr, so that `> pairs.tsv` captures only the table.
    with contextlib.redirect_stdout(sys.stderr):
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            conflicts = check_library(guides, max_mismatches=mismatches)
        for warning in caught:
            colourful_errors("WARNING", warning.message)

        if not conflicts:
            colourful_errors("INFO", f"Checked for --mismatches {mismatches}: no guide pairs are similar enough "
                                     "to compete for reads.")
            return
        wrong = sum(conflict.risk == RISK_WRONG_GUIDE for conflict in conflicts)
        ties = sum(conflict.risk == RISK_TIE for conflict in conflicts)
        colourful_errors("INFO", f"Checked for --mismatches {mismatches}: {len(conflicts)} guide pair(s) can compete "
                                 "for the same reads.")
        if wrong:
            colourful_errors("INFO", f"  {wrong} pair(s) differ by fewer than {2 * mismatches} bases, or one guide lies "
                                     "inside the other: a read with errors can be assigned to the wrong guide or discarded.")
        if ties:
            colourful_errors("INFO", f"  {ties} pair(s) differ by exactly {2 * mismatches} bases: a read with {mismatches} "
                                     "error(s) can be equally close to both guides and is then discarded.")
    rows = [["guide_a", "guide_b", "mismatches", "risk", "nested", "sequence_a", "sequence_b"]]
    rows += [[conflict.name_a, conflict.name_b, str(conflict.mismatches), conflict.risk,
              "yes" if conflict.nested else "no", conflict.sequence_a, conflict.sequence_b]
             for conflict in conflicts]
    if sys.stdout.isatty():  # on screen: aligned columns, differing bases in lowercase
        print()
        for row in rows[1:]:
            row[5], row[6] = mark_differences(row[5], row[6])
        widths = [max(len(row[column]) for row in rows) for column in range(len(rows[0]))]
        for number, row in enumerate(rows):
            cells = []
            for column, (value, width) in enumerate(zip(row, widths)):
                shown = value
                if number > 0 and column in (5, 6):  # sequences: differing (lowercase) bases in yellow
                    shown = "".join(f"{Fore.YELLOW}{base}{Fore.RESET}" if base.islower() else base for base in value)
                cells.append(shown + " " * (width - len(value)))  # pad by the visible length
            print("  ".join(cells).rstrip())
    else:  # redirected to a file: tab-separated
        for row in rows:
            print("\t".join(row))


def available_cpus():
    """
    CPUs this process may use. Respects CPU affinity and job-scheduler allocations
    (e.g. SLURM cpusets) instead of counting every core of the machine.
    """
    if hasattr(os, "process_cpu_count"):  # Python 3.13+; also honours PYTHON_CPU_COUNT
        return os.process_cpu_count() or 1
    if hasattr(os, "sched_getaffinity"):  # Linux
        return len(os.sched_getaffinity(0)) or 1
    return os.cpu_count() or 1


def cpu_counter(param):
    """
    Determine the number of worker processes.

    Without --cpus, all available CPUs minus two are used (minus one with two CPUs,
    one with a single CPU). A requested number is limited to the available CPUs.
    """
    available_cpu = available_cpus()
    if type(param["cpu"]) is not int:
        if available_cpu >= 3:
            return available_cpu - 2
        return 1
    return max(1, min(param["cpu"], available_cpu))
