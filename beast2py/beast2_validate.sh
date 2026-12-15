#!/usr/bin/env bash
# beast2_validate.sh — Headless BEAST2 XML validation.
#
# Validates BEAST2 XML by invoking the BEAST2 v2.7.x XMLParser directly
# (beast.base.parser.XMLParser, via the bundled Beast2Validator tool) without
# requiring JavaFX or the BEAST2 GUI. Prints "VALID: <file>" for each file
# that parses successfully.
#
# Usage:
#   bash beast2_validate.sh <xml-file> [<xml-file> ...]
#
# Environment variables:
#   BEAST2_JAR  path to BEAST.base.jar (default: auto-detected, see below)
#   JAVA_HOME   JDK 17+ home directory. Optional: if unset — or if it points at
#               something older than 17 — a JDK 17+ is searched for among
#               /usr/libexec/java_home, the Homebrew and system JVM directories,
#               and only then `java` on PATH (an old Oracle shim on PATH used to
#               shadow a perfectly usable openjdk@17).
#   BEAST2_VALIDATE_TRACE  set to anything to print which java was chosen
#
# Auto-detection order for BEAST.base.jar:
#   1. $BEAST2_JAR
#   2. newest ~/.beast/2.7/BEAST.base/*/lib/BEAST.base.jar (BEAST2 package dir)
#   3. tools/lib/BEAST.base.jar or lib/BEAST.base.jar next to this script
#
# Exit codes: 0 = all files valid, 1 = at least one file invalid,
#             2 = setup error (jar or Java not found / too old, the bundled
#                 validator helper is not installed, a JRE without
#                 jdk.compiler was the only runtime left, or the JVM crashed
#                 before producing a verdict). Exit 2 is never a verdict about
#                 the XML, and callers must not report it as one.

set -u

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# --- Locate BEAST.base.jar ---------------------------------------------------
# Installation roots BEAST2 actually uses: the per-user ~/.beast/2.7 tree, its
# macOS Application Support mirror, a version-less lib/ layout, and a
# BEAST2_JAR override (which always wins).
BEAST_ROOTS=("$HOME/.beast/2.7" "$HOME/Library/Application Support/BEAST/2.7")
if [ -n "${BEAST2_JAR:-}" ] && [ -f "$BEAST2_JAR" ]; then
    :
else
    BEAST2_JAR=""
    for root in "${BEAST_ROOTS[@]}"; do
        for j in "$root"/BEAST.base/*/lib/BEAST.base.jar \
                 "$root"/BEAST.base/lib/BEAST.base.jar; do
            # loop keeps the last (typically newest) match
            [ -f "$j" ] && BEAST2_JAR="$j"
        done
    done
    if [ -z "$BEAST2_JAR" ]; then
        for j in "$SCRIPT_DIR/tools/lib/BEAST.base.jar" "$SCRIPT_DIR/lib/BEAST.base.jar"; do
            if [ -f "$j" ]; then BEAST2_JAR="$j"; break; fi
        done
    fi
fi
if [ -z "${BEAST2_JAR:-}" ] || [ ! -f "$BEAST2_JAR" ]; then
    echo "ERROR: BEAST.base.jar not found." >&2
    echo "  Install BEAST2 v2.7.x, or set BEAST2_JAR=/path/to/BEAST.base.jar" >&2
    exit 2
fi

# --- Locate Java (>= 17, required by BEAST 2.7.8 class files) ----------------
# A JDK 17+ is searched for among *candidates* rather than taken from `$PATH`:
# macOS boxes very often ship an ancient Oracle `java` shim on PATH (1.8.0_501
# reports "java version \"1.8.0_501\"") while a perfectly good openjdk@17 sits
# in /opt/homebrew, unlinked.  Trusting PATH there would fail the third gate on
# a machine that can run BEAST2 just fine, so the first candidate whose major
# version is >= 17 wins and the rest are only reported if none qualifies.
java_major() {
    # echo the major version of a java binary ("8" for 1.8, "17" for 17.0.9)
    local raw
    raw="$("$1" -version 2>&1 | head -1 | sed -E 's/.*version "([^"]*)".*/\1/')"
    case "$raw" in
        1.[0-9]*) echo "$raw" | sed -E 's/^1\.([0-9]+).*/\1/' ;;
        *)        echo "$raw" | sed -E 's/^([0-9]+).*/\1/' ;;
    esac
}

IS_OK_JAVA() {
    local m
    m="$(java_major "$1")"
    [ -n "$m" ] && [ "$m" -ge 17 ] 2>/dev/null
}

CANDIDATES=()
TRACE=""
# BEAST2_JAVA_CANDIDATES: PATH-style list of java binaries to try first, for a
# JDK installed somewhere the probes below do not cover (and for tests).
if [ -n "${BEAST2_JAVA_CANDIDATES:-}" ]; then
    IFS=':' read -r -a _extra_java <<< "$BEAST2_JAVA_CANDIDATES"
    for cand in "${_extra_java[@]}"; do
        [ -x "$cand" ] && CANDIDATES+=("$cand")
    done
fi
[ -n "${JAVA_HOME:-}" ] && [ -x "${JAVA_HOME}/bin/java" ] && CANDIDATES+=("${JAVA_HOME}/bin/java")

if [ -z "${BEAST2_SKIP_JAVA_HOME_TOOL:-}" ] && [ -x /usr/libexec/java_home ]; then
    # macOS: ask for any 17+ JVM (both the "17+" range syntax and the plain "17")
    for spec in "17+" "17"; do
        h="$(/usr/libexec/java_home -v "$spec" 2>/dev/null || true)"
        if [ -n "$h" ] && [ -x "$h/bin/java" ]; then CANDIDATES+=("$h/bin/java"); fi
    done
fi

# Homebrew / Linux / system JVM directories, newest LTS first
# (BEAST2_SKIP_JDK_PROBES=1 disables this block and the glob below, leaving only
#  BEAST2_JAVA_CANDIDATES, JAVA_HOME, /usr/libexec/java_home and PATH — used by
#  the test that checks the "no JDK 17 anywhere" message is actually reachable.)
if [ -z "${BEAST2_SKIP_JDK_PROBES:-}" ]; then
for home in /opt/homebrew/opt/openjdk@21 /opt/homebrew/opt/openjdk@17 \
            /opt/homebrew/opt/openjdk /opt/homebrew/Cellar/openjdk@17 \
            /usr/local/opt/openjdk@21 /usr/local/opt/openjdk@17 /usr/local/opt/openjdk \
            /usr/lib/jvm/java-21-openjdk /usr/lib/jvm/java-17-openjdk \
            /usr/lib/jvm/default-java; do
    for cand in "$home/libexec/openjdk.jdk/Contents/Home/bin/java" "$home/bin/java"; do
        [ -x "$cand" ] && CANDIDATES+=("$cand")
    done
done
for cand in /Library/Java/JavaVirtualMachines/*/Contents/Home/bin/java \
            /usr/lib/jvm/*/bin/java; do
    [ -x "$cand" ] && CANDIDATES+=("$cand")
done
fi

# PATH last: it is the least specific thing available
p="$(command -v java || true)"
[ -n "$p" ] && CANDIDATES+=("$p")

JAVA=""
for cand in "${CANDIDATES[@]}"; do
    if IS_OK_JAVA "$cand"; then JAVA="$cand"; break; fi
    TRACE="$TRACE  rejected (<17 or unreadable): $cand (major $(java_major "$cand"))
"
done

if [ -z "$JAVA" ]; then
    echo "ERROR: BEAST 2.7.8 needs a JDK 17 or newer and none was found." >&2
    printf '%s' "$TRACE" >&2
    echo "  Set JAVA_HOME to a JDK 17+ installation (e.g. brew install openjdk@17)." >&2
    exit 2
fi

JAVA_MAJOR="$(java_major "$JAVA")"
if [ -n "${BEAST2_VALIDATE_TRACE:-}" ]; then
    echo "[beast2_validate] using java $JAVA_MAJOR at $JAVA" >&2
fi

# --- Build classpath ---------------------------------------------------------
# BEAST.base is a self-contained jar; launcher.jar/classes provide the
# beast.pkgmgmt package-manager classes used by Beast2Validator.
CLASSPATH="$BEAST2_JAR:$SCRIPT_DIR/tools/launcher.jar:$SCRIPT_DIR/tools/classes"

# Add-on packages installed under the same roots (EBSP, BD Skyline Serial, ...),
# skipping the BEAST.base jar already on the classpath.
for root in "${BEAST_ROOTS[@]}"; do
    for j in "$root"/*/*/lib/*.jar; do
        [ -f "$j" ] || continue
        case "$j" in
            "$BEAST2_JAR") continue ;;
        esac
        case "$j" in
            */BEAST.base.jar) continue ;;
            *) CLASSPATH="$CLASSPATH:$j" ;;
        esac
    done
done

# --- Refuse DTD/entity constructs up front -----------------------------------
# The upstream XMLParser uses a default DocumentBuilderFactory at this entry
# point, so this Java validation path is NOT a sandbox for untrusted XML.
# Anything carrying a DOCTYPE or ENTITY declaration is refused here, before
# the JVM is started, whatever the rest of the pipeline decided.
for xml_file in "$@"; do
    [ -f "$xml_file" ] || continue
    if grep -qiE '<!DOCTYPE|<!ENTITY' "$xml_file"; then
        echo "INVALID: $xml_file" >&2
        echo "  DTD or entity constructs are refused: this validation entry" >&2
        echo "  point is not an untrusted-XML sandbox. Remove the DOCTYPE/" >&2
        echo "  ENTITY declaration and validate again." >&2
        exit 1
    fi
done

# --- Run the headless validator ----------------------------------------------
# The validator itself has to be resolvable before java is reached. Without it the
# class path above resolves to nothing runnable, and java answers with a
# localized "could not find or load main class" on stderr and exit 1 -- which is
# indistinguishable, to a caller gating on exit codes, from "BEAST2 rejected this
# model". A missing *tool* is a setup error (2), never a verdict (1), so a CI job
# that only ever sees exit 1 as "invalid XML" cannot go green on an unrun check.
#
# The class is shipped twice: as tools/classes/Beast2Validator.class and as an
# entry inside tools/launcher.jar. The jar copy is what makes the check work on
# a JRE-only host when the class directory was not installed; the directory copy
# is what makes it work when the jar predates the entry. Only when neither
# resolves -- or when the .java source fallback is needed -- does the launcher
# need anything more than what the parser itself needs.
if [ ! -f "$SCRIPT_DIR/tools/classes/Beast2Validator.class" ] &&
    [ ! -f "$SCRIPT_DIR/tools/launcher.jar" ] &&
    [ ! -f "$SCRIPT_DIR/tools/Beast2Validator.java" ]; then
    echo "ERROR: the BEAST2 parse gate could not be run:" >&2
    echo "  the bundled validator (beast2py/tools/classes/Beast2Validator.class," >&2
    echo "  beast2py/tools/launcher.jar or beast2py/tools/Beast2Validator.java) was" >&2
    echo "  not found next to this launcher, at $SCRIPT_DIR/tools." >&2
    echo "  Reinstall Beast2Py from a complete source tree, or pass the path of a" >&2
    echo "  beast2_validate.sh that ships the validator (--beast2-path)." >&2
    exit 2
fi

# JVM-level failure signatures that mean "the check never ran", as opposed to
# "BEAST2 looked at the model and refused it". These are matched only against
# the validator JVM's own output. A missing add-on class is deliberately NOT in
# this list: BEAST2 refusing a model because an add-on is absent stays a
# verdict (1), which is what the gate has always reported.
SETUP_CRASH_RE='Could not find or load main class Beast2Validator|Module jdk\.compiler not in boot Layer|UnsupportedClassVersionError|A JNI error has occurred|InternalError: (java|beast)'

STDOUT_LOG="$(mktemp)"
STDERR_LOG="$(mktemp)"
trap 'rm -f "$STDOUT_LOG" "$STDERR_LOG"' EXIT

"$JAVA" -cp "$CLASSPATH" Beast2Validator "$@" >"$STDOUT_LOG" 2>"$STDERR_LOG"
RC=$?
cat "$STDOUT_LOG"
cat "$STDERR_LOG" >&2
COMBINED="$(cat "$STDOUT_LOG" "$STDERR_LOG")"

if [ "$RC" -ne 0 ] && printf '%s' "$COMBINED" | grep -qE 'Could not find or load main class Beast2Validator'; then
    # Neither the class directory nor the jar carried the class. Retry in JDK
    # single-file source mode, which compiles in memory -- but only when the
    # running JVM actually contains jdk.compiler. A JRE 17 satisfies every BEAST2
    # requirement except this one, and without the guard the fallback died with
    # "Module jdk.compiler not in boot Layer" and exit 1, i.e. it reported a
    # missing compiler as an invalid analysis.
    if [ -f "$SCRIPT_DIR/tools/Beast2Validator.java" ] &&
        "$JAVA" --list-modules 2>/dev/null | grep -q '^jdk\.compiler'; then
        exec "$JAVA" -cp "$CLASSPATH" "$SCRIPT_DIR/tools/Beast2Validator.java" "$@"
    fi
    echo "ERROR: the BEAST2 parse gate could not be run:" >&2
    echo "  Beast2Validator was not found on the class path, and the source" >&2
    echo "  fallback needs jdk.compiler, which this Java runtime ($JAVA_MAJOR) does" >&2
    echo "  not provide (a JRE, not a JDK). Exit 2 means the check did not run, not" >&2
    echo "  that the XML is invalid. Install a JDK 17+ or reinstall Beast2Py." >&2
    exit 2
fi

if [ "$RC" -ne 0 ] && printf '%s' "$COMBINED" | grep -qiE "$SETUP_CRASH_RE"; then
    echo "ERROR: the BEAST2 parse gate crashed before producing a verdict (exit $RC)." >&2
    echo "  The message above is a setup failure, not a judgement about the XML." >&2
    exit 2
fi

exit "$RC"
