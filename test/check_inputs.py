#!/usr/bin/env python3
"""Check that the inputs of AORSA2D are consistent:

  - every input in the namelist has a default and a comment, is used in the code, and is described in
    doc/aorsa2d_namelist_descriptions.md with the same default,
  - that page has no other inputs,
  - the lists of removed inputs in src/aorsa2din_mod.f90 and python/update_input.py are the same, and have no name
    that is still an input,
  - the input files in test/ and examples/ have only inputs that exist.

Prints the problems. The exit status is their number. Needs nothing but Python.
"""
import glob, os, re, sys

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
sys.path.insert(0, os.path.join(ROOT, 'python'))
import update_input

NUMBER = r'[-+]?\d+(?:\.\d+)?(?:e[-+]?\d+)?'
problems = []


def source(name):
    with open(os.path.join(ROOT, name), errors='replace') as f: return f.read()


def code(name):
    """A source file without comments"""
    fixed = name.endswith(('.f', '.F'))
    return '\n'.join(l.split('!')[0] for l in source(name).split('\n') if not (fixed and l[:1] in 'cC*')).lower()


def split(text):
    """At commas outside of brackets"""
    return [x.strip() for x in re.findall(r'(?:[^,()]|\([^()]*\))+', text) if x.strip()]


def value(text):
    """Number, logical or string in one form, so that 2.0000E+00 and 2.0 are the same"""
    text = text.strip().strip('`').lower()
    try: return float(text.replace('d', 'e') if re.match(r'[-+.\d]', text) else text)
    except ValueError: return text


module = source('src/aorsa2din_mod.f90')

# ---- declarations: name -> (default, has a comment)
declared, comment = {}, False
for line in module.split('contains')[0].split('\n'):
    m = re.match(r'\s*(?:integer|real|logical|character\(\d+\))\s*::\s*([^!]*)(!.*)?$', line)
    if not m:
        if not line.strip() or '---' in line: comment = False
        continue
    for item in split(m[1]):
        name, _, default = item.partition('=')
        declared[re.sub(r'\(.*', '', name).strip().lower()] = default.strip()
        comment = bool(m[2]) or comment                  # the next ones in a block can share it
        if not comment: problems.append('no comment: ' + name.strip())

# ---- the namelist groups
groups = re.findall(r'namelist\s*/(\w+)/((?:[^\n]*&\s*\n)*[^\n]*)', module)
inputs = [n.strip().lower() for _, body in groups for n in body.replace('&', ' ').replace('\n', ' ').split(',')]
for n in sorted({n for n in inputs if inputs.count(n) > 1}): problems.append('twice in the namelist: ' + n)
for n in inputs:
    if not declared.get(n): problems.append('no default: ' + n)

# ---- used outside of the module, or in it after the inputs were read
used = '\n'.join(code(os.path.relpath(f, ROOT)) for f in glob.glob(ROOT + '/src/*.[fF]*') + glob.glob(ROOT + '/src/*.inc')
                 if not f.endswith('aorsa2din_mod.f90'))
for n in inputs:
    if not re.search(r'(?<![\w%%])%s(?!\w)' % re.escape(n), used): problems.append('not used: ' + n)

# ---- the documentation: | `name` | default | text, where the text can name more inputs of the same kind
page, described = source('doc/aorsa2d_namelist_descriptions.md'), {}
for name, default, text in re.findall(r'(?m)^\| `(\w+)` \| (.*?) \| (.*) \|$', page):
    if name.lower() in described: problems.append('described twice: ' + name)
    described[name.lower()] = default
    kind = re.sub(r'\d', '', name.lower())
    for more, given in re.findall(r'`(\w+)`(?: = (%s))?' % NUMBER, text):
        if more.lower() != name.lower() and re.sub(r'\d', '', more.lower()) == kind and more.lower() in inputs:
            described.setdefault(more.lower(), given or default)
# "`amu3` `amu4` = 12.0": the default stands after the last name
for run, given in re.findall(r'((?:`\w+` )+)= (%s)' % NUMBER, page):
    for n in re.findall(r'\w+', run): described[n.lower()] = given
for n in inputs:
    if n not in described: problems.append('not described: ' + n); continue
    if n != 'nphi_array' and value(described[n]) != value(declared[n]):        # nphi_array has to be given
        problems.append('default of %s: %s in the source, %s in the documentation' % (n, declared[n], described[n]))
for n in described:
    if n not in inputs: problems.append('described, but not an input: ' + n)

# ---- removed inputs
removed = {x.lower() for x in re.findall(r"'(\w+)', '", module.split('removed(2,')[1].split('], [2,')[0])}
block = re.search(r'unused = (.*?)\n\n', module, re.S)[1]
unused = set(' '.join(re.findall(r"'([^']*)'", block)).split())
for a, b, name in ((removed, {x.lower() for x in update_input.REPLACED}, 'removed'), (unused, set(update_input.UNUSED), 'unused')):
    for n in sorted(a ^ b): problems.append('list %s differs from python/update_input.py: %s' % (name, n))
for n in sorted((removed | unused) & set(inputs)): problems.append('removed, but still an input: ' + n)
for n in sorted(removed & unused): problems.append('in both lists of removed inputs: ' + n)

# ---- input files
files = glob.glob(ROOT + '/test/*/aorsa2d.in') + glob.glob(ROOT + '/examples/*/aorsa2d.in')
for f in files:
    text, groups = update_input.clean(open(f).read())
    for _, a, b in groups:
        for n in re.findall(r'(\w+)\s*(?:\([^()]*\)\s*)?=', text[a:b]):
            if n.lower() not in inputs: problems.append('%s: no input %s' % (os.path.relpath(f, ROOT), n))

print('\n'.join(problems) if problems else
      '%d inputs: all used and described; %d input files checked' % (len(inputs), len(files)))
sys.exit(min(len(problems), 100))
