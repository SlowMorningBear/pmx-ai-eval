"""Screen tracked UTF-8 files for non-Latin scripts, allowing scientific notation.

Run with python -m harness.english_audit. This does not identify Latin-script
languages, check grammar, or inspect the contents of PNG images.
"""
import gzip
import html
from pathlib import Path
import re
import subprocess
import unicodedata


ESCAPE = re.compile(r"\\u([dD][89abAB][\da-fA-F]{2})\\u([dD][c-fC-F][\da-fA-F]{2})"
                    r"|\\u([\da-fA-F]{4})|\\U([\da-fA-F]{8})")


def decode_escape(match):
    high, low, short, long = match.groups()
    if high:
        return chr(0x10000 + ((int(high, 16) - 0xD800) << 10) + int(low, 16) - 0xDC00)
    value = int(short or long, 16)
    return chr(value) if value <= 0x10FFFF else match.group()


def suspect(text):
    if "\\u" in text or "\\U" in text:
        text = ESCAPE.sub(decode_escape, text)
    if "&#" in text:
        text = html.unescape(text)
    for char in re.findall(r"[^\x00-\x7f]", text):
        if unicodedata.name(char, "").startswith(("CJK ", "FULLWIDTH ")):
            return True
        if char.isalpha() and char != "µ" and not unicodedata.name(char, "").startswith(("LATIN ", "GREEK ")):
            return True
    return False


def findings(root, name):
    if suspect(name):
        yield f"{name}: path"
    path = root / name
    if path.is_symlink():
        yield f"{name}: symlink not scanned"
        return
    data = path.read_bytes()
    if data.startswith(b"\x89PNG\r\n\x1a\n"):
        return
    if data.startswith(b"\x1f\x8b"):
        data = gzip.decompress(data)
    text = data.decode("utf-8")
    if text.isascii() and "\\" not in text and "&#" not in text:
        return
    for number, line in enumerate(text.splitlines(), 1):
        if suspect(line):
            yield f"{name}:{number}"


def main():
    root = Path(__file__).resolve().parents[1]
    names = subprocess.check_output(["git", "ls-files", "-z"], cwd=root).decode().split("\0")[:-1]
    count = 0
    for name in names:
        for finding in findings(root, name):
            print(finding)
            count += 1
    print(f"{len(names)} tracked paths, {count} findings (PNG contents excluded)")
    return int(bool(count))


if __name__ == "__main__":
    raise SystemExit(main())
