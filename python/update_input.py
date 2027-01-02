#!/usr/bin/env python3
"""Convert an aorsa2d.in of an older version of AORSA2D.

  python/update_input.py OLD          show what would change
  python/update_input.py OLD NEW      write the new file (NEW may be OLD)

Takes out the inputs that had no effect or only one possible value, and those that
another input decides. Comments and layout are kept. Lines that begin with CHECK need
a look: a removed input had a value that did something.
"""
import re
import sys

GROUPS = ('aorsa2din', 'state')

# Removed without a replacement. unused in src/aorsa2din_mod.f90 has the same names
UNUSED = set("""
    adip alim alphan_slo amu_slo aplasm b0 b1rat b2rat betan_slo dfreq dkz dthetant0 efold ekappa epszet eqdsk_special
    eslowev flat grad i_write iabsorb ibackground ibessel idens iequat iexact iez inu iprint iql iqprof iqx iroot
    itemp izfunc n_bin nabs ndisti3 ndisti4 ndisti5 ndisti6 nfreqm nkzm nmodeslb nnode_local nnode_overlap nstep nwdot
    psipte psipti1 psipti2 psipti3 psipti4 psipti5 psipti6 q0 ql_plot_interp rt rzoom1 rzoom2 theta_ant wdelt2 wdelta xbnch xdelt2
    xdelta xleft xnu1ad xnu2ad xnu3ad xnu4ad xnu5ad xnu6ad xnuabs xnudip xnuead xnwall xright xwall ymax yzoom1 yzoom2
    z_slo
    s_ant_model_src s_distribution_fun s_m_impurity s_m_s s_nrho_t s_nspec s_nspec_th s_q_s s_ql_operator s_r0_mach
    s_r_axis s_r_max s_r_min s_rho_t_grid s_s_name s_t0 s_t1 s_z0_mach s_z_axis s_z_max s_z_min s_zeff
""".split())
# removed in src/aorsa2din_mod.f90 has the same names, with a hint
REPLACED = set("""
    nphi_number signbz igeom isolve ndiste use_no_damp root write_for_azzam odd_order eta_slo
    xnslo xnslolim nphi_sum_only plot_only read_ztable dfquotient rmin_zoom rmax_zoom yplot
""".split())

# Values that need no comment, and what to say about others
FINE = {
    'signbz': ((1,), 'it only changed the sum over the modes. The sign of B is taken from the g-file'),
    'igeom': ((5,), 'only equilibria from a g-file (igeom = 5) worked'),
    'isolve': ((1,), 'to read a solution, set read_solution = .true.'),
    'ndiste': ((0,), 'the electrons are always Maxwellian'),
    'ndisti3': ((0,), 'only ions 1 and 2 can have a distribution from CQL3D'),
    'ndisti4': ((0,), 'only ions 1 and 2 can have a distribution from CQL3D'),
    'ndisti5': ((0,), 'only ions 1 and 2 can have a distribution from CQL3D'),
    'ndisti6': ((0,), 'only ions 1 and 2 can have a distribution from CQL3D'),
    'use_no_damp': ((False,), 'the currents and E*.J now always have the artificial terms'),
    'root': (('none',), 'the field is now always the sum of all modes'),
    'write_for_azzam': ((False,), 'the matrix is not written any more'),
    'eqdsk_special': ((0,), 'the special equilibrium was removed before'),
    'odd_order': ((0,), 'the terms of odd order were removed. symmetric_op has the gradients along the field line'),
    'eta_slo': ((0,), 'slowing-down ions were removed'),
    'xnslo': ((0,), 'slowing-down ions were removed'),
    'xnslolim': ((0,), 'slowing-down ions were removed'),
    'nphi_sum_only': ((False,), 'every run with several toroidal modes makes the sum'),
    'plot_only': ((False,), 'the plots are made after the run: python/plot_aorsa.py'),
    'read_ztable': ((False,), 'the table of the electron Z functions is always calculated'),
}
# The same for inputs that are still there
POSSIBLE = {
    'i_antenna': ((0, 1), 'random currents (2 to 4) were removed: the code stops'),
    'eqtype': (('tokamak', 'mirror'), 'other types were removed: the code stops'),
    'nzfun': ((0, 1), 'the Z functions of Smithe (2 and 3) were removed: the code stops'),
    'z2_electron': ((0, 1), 'the expansion along the field line (2) was removed: the code stops'),
}


def clean(text):
    """The text with comments, strings and all outside of the groups blanked, at the same positions.
    Contents of strings become 'q'. Also returns the groups: [(name, start, end)]."""
    out, groups = list(text), []
    i, name = 0, None
    while i < len(text):
        c = text[i]
        if c == '!':
            j = text.find('\n', i)
            j = len(text) if j < 0 else j
            out[i:j] = ' '*(j - i)
            i = j
            continue
        if c in '&$':
            word = re.match(r'\w*', text[i + 1:])[0].lower()
            if name is None and word in GROUPS:
                name, start = word, i + 1 + len(word)
                i = start
                continue
            if name is not None and word == 'end':
                groups.append((name, start, i))
                name = None
        elif name is None:
            if c != '\n':
                out[i] = ' '
        elif c in '\'"':
            j = text.find(c, i + 1)
            if j < 0:
                raise SystemExit(f'line {text.count(chr(10), 0, i) + 1}: a string without an end')
            out[i + 1:j] = [x if x == '\n' else 'q' for x in text[i + 1:j]]
            i = j
        elif c == '/':
            groups.append((name, start, i))
            name = None
        i += 1
    return ''.join(out), groups


class Item:
    """One assignment: name(index) = value, at text[start:end]"""
    def __init__(self, text, plain, name, index, start, value, end):
        end = value + len(plain[value:end].rstrip())
        self.name, self.index, self.start, self.end = name.lower(), index or '', start, end
        kept = ''.join(t for t, p in zip(text[value:end], plain[value:end]) if p != ' ' or t in ' \n')
        self.value = kept.strip().rstrip(',').strip()

    def words(self):
        """The values as numbers, True, False or strings. 3*x becomes three values"""
        out = []
        for n, q, s, w in re.findall(r'(?:(\d+)\*)?(?:([\'"])(.*?)\2|([^\s,\'"]+))', self.value, re.S):
            out += [s.rstrip() if q else number(w)]*int(n or 1)
        return out


def number(word):
    low = word.lower()
    if re.fullmatch(r'\.?[tf]\w*\.?', low):
        return low.lstrip('.')[0] == 't'
    try:
        x = float(re.sub('[dq]', 'e', low))
        return int(x) if x == int(x) else x
    except (ValueError, OverflowError):
        return word


def items(text):
    plain, groups = clean(text)
    found = []
    for _, start, end in groups:
        ms = list(re.finditer(r'([A-Za-z]\w*)\s*(\([^)]*\))?\s*=', plain[start:end]))
        for m, nxt in zip(ms, ms[1:] + [None]):
            stop = start + nxt.start() if nxt else end
            found.append(Item(text, plain, m[1], m[2], start + m.start(), start + m.end(), stop))
    return found


def apply(text, change):
    """Change or remove items. A line on which nothing is left goes, with its comment."""
    plain = clean(text)[0]
    keep, new = [True]*len(text), {}
    for it, t in change.items():
        keep[it.start:it.end] = [False]*(it.end - it.start)
        if t:
            new[it.start] = t + ','*text[it.start:it.end].endswith(',')
    out, pos = [], 0
    for line in text.splitlines(keepends=True):
        r = range(pos, pos + len(line))
        pos += len(line)
        if all(keep[i] for i in r):
            out.append(line)
            continue
        left = ''.join(plain[i] for i in r if keep[i]).strip()
        add = any(i in new for i in r)
        if not left and not add:
            if not ''.join(plain[i] for i in r).strip():    # a comment line inside of a long value
                out.append(line)
            continue
        s, skip = '', False
        for i in r:
            if i in new:
                s, skip = s + new[i], False
            elif keep[i]:
                if not (skip and text[i] in ' \t'):
                    s, skip = s + text[i], False
            elif not add:
                skip = True
        out.append(s.rstrip() + '\n' if line.endswith('\n') else s)
    return ''.join(out)


def convert(text):
    """The new text, and a list of what was done"""
    its, change, log = items(text), {}, []
    if not its:
        raise SystemExit('no namelist group &aorsa2din with a value in this file')
    last = {it.name: it for it in its}

    def value(name):
        words = last[name].words() if name in last else []
        return words[0] if words else None

    # nphi_array had nphi_number values, and zeros where none was given
    if 'nphi_number' in last:
        n, modes = value('nphi_number'), [it for it in its if it.name == 'nphi_array']
        if any(it.index for it in modes):
            log.append(f'CHECK: give nphi_array as one list with {n} values')
        else:
            given = modes[-1].words() if modes else []
            new = (given + [0]*n)[:n]
            if len(given) < n:
                log.append(f'CHECK: nphi_array had {len(given)} values, nphi_number was {n}. The others were 0')
            line = 'nphi_array = ' + ', '.join(map(str, new))
            if not modes:
                change[last['nphi_number']] = line
            elif given != new:
                change.update({it: '' for it in modes[:-1]})
                change[modes[-1]] = line
                log.append(f'nphi_array cut to {n} value{"s"*(n > 1)}')
    elif 'nphi_array' in last:
        log.append('nphi_number is not given: every value of nphi_array is a mode')

    for name, (good, text_) in {**FINE, **POSSIBLE}.items():
        if name in last and value(name) not in good:
            log.append(f'CHECK: {name} = {last[name].value}: {text_}')
    if 's_rho_t_grid' in last and 's_rho_n_grid' in last:
        n = value('s_nrho_n') or 0
        if last['s_rho_t_grid'].words()[:n] != last['s_rho_n_grid'].words()[:n]:
            log.append('CHECK: S_rho_T_grid differs from S_rho_n_grid. The code always used S_T_s on S_rho_n_grid')

    gone = [it for it in its if it.name in UNUSED | REPLACED and it not in change]
    change.update({it: '' for it in gone})
    if gone:
        log.append('removed: ' + ', '.join(sorted({it.name for it in gone})))
    return apply(text, change), log


def main():
    if len(sys.argv) not in (2, 3) or sys.argv[1].startswith('-'):
        raise SystemExit(__doc__)
    with open(sys.argv[1], encoding='latin-1', newline='') as f:
        text = f.read()
    new, log = convert(text.replace('\r\n', '\n'))
    if '\r\n' in text:
        new = new.replace('\n', '\r\n')
    print(f'{sys.argv[1]}:')
    for line in log or ['nothing to do']:
        print('  ' + line)
    if len(sys.argv) == 3:
        with open(sys.argv[2], 'w', encoding='latin-1', newline='') as f:
            f.write(new)


if __name__ == '__main__':
    main()
