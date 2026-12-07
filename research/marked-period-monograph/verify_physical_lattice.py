"""Certify all 81,000 integer moments and the nine physical integral matrices.

Usage: python verify_physical_lattice.py [source] [--output receipt.json]
Reads the original outward transition enclosures. Requires python-flint and the
sibling verify_signed_contour.py. No archived Python or pickle is executed.
"""
from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
from zipfile import ZipFile

from flint import acb, acb_mat, arb, ctx, fmpz_mat
from verify_signed_contour import evaluate, read_ball, normalized_vanishing_period


def assemble_columns(columns, kind):
    return kind(columns[0].nrows(), len(columns),
                [v[i,0] for i in range(columns[0].nrows()) for v in columns])


def orbits(words, actions, seed, readout, kind):
    left, right = [], []
    for w in words:
        a, b = readout, seed
        for g in w:
            a = a*actions[g]
        for g in reversed(w):
            b = actions[g]*b
        left.append(a.transpose())
        right.append(b)
    return assemble_columns(left,kind).transpose(), assemble_columns(right,kind)


def run(archive):
    assert sha256(archive.read_bytes()).hexdigest() in {
        '178f1a371759127c4b2ac848f986d55d1792c4d86bb063c325535b9dc9415007',
        '2950c4d1562043994a0a6593d5faf32486b61a84d87ffd1290c03f6ccd22e856',
    }
    source_zip = ZipFile(archive)
    digests = {}
    def member(name):
        path = 'k3pi6/'+name
        blob = source_zip.read(path)
        digests[path] = sha256(blob).hexdigest()
        return blob
    ctx.prec=320
    active = json.loads(member('active_sup.json'))
    gauge = json.loads(member('line_regular_38.json'))
    assert active == gauge['idx']
    n = len(active)
    def ball_matrix(name, width=n):
        vals = [read_ball(s) for s in member(name).decode().splitlines()]
        return acb_mat(n,width,vals)
    ids = {'4':'4','-12':'12','-16':'16','1':'1','0':'0','-1':'m1','-4':'m4','-9':'m9','9':'9'}
    base, small, monodromy = {}, {}, {}
    for g,key in ids.items():
        base[g] = ball_matrix('phi_L'+key+'.txt')
        small[g] = ball_matrix('phi_circle.txt' if g=='-16' else 'phi_c'+key+'.txt')
        monodromy[g] = base[g].inv()*small[g]*base[g]
    scalar=acb_mat(1,n,[acb(int(k==60)) for k in active])
    s=acb(-16,arb('1.5'))
    for row,col,num,den in gauge['Pi']:
        if row==60:
            j=active.index(col)
            scalar[0,j]-=evaluate(num,s)/evaluate(den,s)
    identity=acb_mat(n,n,[acb(int(i==j)) for i in range(n) for j in range(n)])
    kappa=acb(0,-2*arb.pi()**2/(arb(3)**7*arb(3).sqrt()))
    unit=acb(0,2*arb.pi())**3
    period, _tail=normalized_vanishing_period(s)
    readout=scalar*(small['-16']-identity)*base['-16']*(kappa*s/(2*unit*period))
    seed=ball_matrix('V_a.txt',1)
    words=[()]+[(g,) for g in ids]+[(a,b) for a in ids for b in ids if (a,b)!=('9','9')]
    uncut_left, uncut_right=orbits(words,monodromy,seed,readout,acb_mat)
    candidate=json.loads(member('integer_rep.json'))
    actions={g:fmpz_mat([[int(x) for x in row] for row in M]).transpose() for g,M in candidate['rho'].items()}
    seed_z=fmpz_mat(11,1,[int(v) for v in candidate['V_coords']])
    ell_z=fmpz_mat(1,11,[int(row[0]) for row in candidate['basis_in_Hankel_rows']])
    integer_left, integer_right=orbits(words,actions,seed_z,ell_z,fmpz_mat)
    word_proof={'distinct_tables':10,'entries_per_table':len(words)**2,'tables':{},'member_sha256':digests}
    for g in [None,*ids]:
        H = uncut_left*uncut_right if g is None else uncut_left*monodromy[g]*uncut_right
        exact = integer_left*integer_right if g is None else integer_left*actions[g]*integer_right
        max_rad=arb(0)
        for i in range(len(words)):
            for j in range(len(words)):
                z=H[i,j]
                assert z.imag.contains(0) and z.real.unique_fmpz()==exact[i,j], (g,i,j,z,exact[i,j])
                max_rad=max(max_rad,z.imag.rad(),z.real.rad())
        name='empty' if g is None else g
        word_proof['tables'][name]={'max_coordinate_radius':str(max_rad),'entries_verified':len(words)**2}
        if g is None:
            labels=json.loads(member('rank_certificate.json'))
            row_inds=[words.index(tuple(w)) for w in labels['rows']]
            col_inds=[words.index(tuple(w)) for w in labels['cols']]
            minor=fmpz_mat(11,11,[exact[i,j] for i in row_inds for j in col_inds])
            assert abs(minor.det())==95551488 and exact.rank()==11
            smith=exact.snf()
            word_proof['minor_determinant']=int(minor.det())
            word_proof['hankel_smith_nonzero']=[int(smith[i,i]) for i in range(11)]
            assert int((ell_z*seed_z)[0,0])==-1
        else:
            det=int(actions[g].det())
            assert abs(det)==1
            word_proof['tables'][name]['determinant']=det
    word_proof['exact_integral_representation']=True
    return word_proof


def main():
    cli=ArgumentParser(description=__doc__)
    cli.add_argument('archive', nargs='?', default=Path(__file__).resolve().parent.parent/'uncut-threshold-source'/'threshold_replay_inputs.zip',type=Path)
    cli.add_argument('--output',type=Path)
    args=cli.parse_args()
    result=json.dumps(run(args.archive),indent=2)+'\n'
    if args.output:
        args.output.write_text(result)
    else:
        print(result,end='')


if __name__=='__main__':
    main()
