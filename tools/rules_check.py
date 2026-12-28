#!/usr/bin/env python3
"""rules_check -- the depression hierarchy, checked against its rules by code that shares none with the library.

Every other test here compares builds that share sill.hpp, flood_order.hpp and ConstructHierarchy, so an error in those
would show in none of them. This one is written from the rules as they are stated (FLAT_ORDER_REPORT.md):
  1. water goes to the lowest ground beside it;
  2. a flat is one place, when a depression claims it and when water crosses it as a rim;
  3. an exit is ground at its own level;
  4. where the ground ties, the northernmost place, then the westernmost.
For each of many small maps, rasters and networks with exits, it
  * predicts every cell's leaf depression and the receivers that the rules allow;
  * finds, by brute force over all crossings, the lowest way out of every depression, leaf or merged, and holds the
    library's sill, sill cell, spill target, cell count, volume and kind of exit to it;
  * checks that the tree is one: children that spill into each other at one level, parents no lower than children, and
    links to the ocean only through depressions that have found it;
  * checks that no leaf is without depth;
  * counts on its own where position decided, and holds the library's counts and marks to that;
  * sorts each leaf's cells on its own, and holds the library's filling order (filling_order.hpp) to that.
One thing it does not decide: which two of a ring of three or more depressions merge first. It accepts the second of
such a pair going back over the first one's sill, and counts these.

    rules_check.py <rules_check_dump.exe> <seed> <maps> <kinds, comma-separated> [failures to print]
Kinds: free (no ties), levels, plain, zeros (0 and -0), net (networks with exits); with big before it, maps up to 16 by 16.
Exit status 1 if any map fails."""
import sys, subprocess, random, math, collections, struct
INF=float('inf'); NOV=4294967295
f32=lambda v: struct.unpack('f',struct.pack('f',v))[0]

def neighbors(W,H,mask):
    nb=[[] for _ in range(W*H)]
    for i in range(W*H):
        if not mask[i]: continue
        x,y=i%W,i//W
        for dy in(-1,0,1):
            for dx in(-1,0,1):
                if(dx or dy) and 0<=x+dx<W and 0<=y+dy<H and mask[(y+dy)*W+x+dx]: nb[i].append((y+dy)*W+x+dx)
    return nb

def exits_of(W,H,z,mask,ek,el):
    """One exit a cell: the lowest of those toward places with no cell, and of equals the smaller kind."""
    ex={}
    for i in range(W*H):
        if not mask[i]: continue
        x,y=i%W,i//W; best=None
        for dy in(-1,0,1):
            for dx in(-1,0,1):
                X,Y=x+dx,y+dy
                if not(dx or dy) or not(0<=X<W and 0<=Y<H): continue
                j=Y*W+X
                if mask[j] or not ek[j]: continue
                e=(el[j] if ek[j]==1 else z[i], ek[j])
                if best is None or e<best: best=e
        if best: ex[i]=best
    return ex

def predict(W,H,z,mask,ex):
    """Rules 1 to 4. Returns per cell: leaf (pit cell, or 'O'), onward elevation, and the set of receivers the rules allow."""
    n=W*H; nb=neighbors(W,H,mask); land=[i for i in range(n) if mask[i]==1]
    E=lambda c: ex[c][0] if (c in ex and mask[c]==1) else INF
    lowest={c: min([z[c]]+[z[m] for m in nb[c]]+[E(c)]) for c in land}
    flat={c for c in land if lowest[c]==z[c]}
    comp={}                                             # flat cell -> its flat (a frozenset)
    for c in sorted(flat):
        if c in comp: continue
        F=[c]; seen={c}
        for a in F:
            for m in nb[a]:
                if m in flat and m not in seen: assert z[m]==z[c]; seen.add(m); F.append(m)
        fs=frozenset(F)
        for a in F: comp[a]=fs
    leaf={}; onward={}; recv={}; key_of_flat={}
    for i in range(n):
        if mask[i]==2: leaf[i]='O'; onward[i]=z[i]
    def key(c,m):                                       # the place m, as c's water or a flat finds it
        if m=='exit': return (1,c)
        if mask[m]==2: return (2,m)
        if m in flat: return key_of_flat[comp[m]][0]
        return (0,lowest[m],m)
    for L in sorted({z[c] for c in land}):
        for c in sorted(c for c in land if z[c]==L and c not in flat):   # sloping cells: to the lowest ground beside
            cands=[m for m in nb[c] if z[m]==lowest[c]]+(['exit'] if E(c)==lowest[c] else [])
            ks=[(key(c,m),m) for m in cands]; best=min(k for k,_ in ks)
            win=[m for k,m in ks if k==best]
            leaf[c]='O' if win[0]=='exit' else leaf[win[0]]
            assert all(('O' if m=='exit' else leaf[m])==leaf[c] for m in win)
            onward[c]=lowest[c]; recv[c]=set(-2 if m=='exit' else m for m in win)
        for F in {comp[c] for c in flat if z[c]==L}:                      # a flat is one place
            places=[]
            for a in F:
                for m in nb[a]:
                    if z[m]==L and m not in flat: places.append(((2,m),m) if mask[m]==2 else ((0,lowest[m],m),m))
                if E(a)==L: places.append(((1,a),'exit'))
            if places:
                k,m=min(places, key=lambda p:p[0]); lf='O' if m=='exit' else leaf[m]; on=lowest[m] if k[0]==0 else L
            else:
                k=(3,min(F)); lf=min(F); on=L
            key_of_flat[F]=(k,)
            for a in F: leaf[a]=lf; onward[a]=on
    return leaf,onward,recv,nb,lowest,flat,comp,key_of_flat

class Bad(Exception): pass

def audit(W,H,z,mask,ex,area,out,strict_recv=True):
    """out: the library's answer, parsed. Raises Bad with what is wrong."""
    n=W*H; cells=[i for i in range(n) if mask[i]]; idx={c:k for k,c in enumerate(cells)}
    lab=dict(zip(cells,out['L'])); rcv=dict(zip(cells,out['R'])); deps=out['D']
    leaf,onward,recv,nb,lowest,flat,comp,kof=predict(W,H,z,mask,ex)
    tocell=lambda k: cells[k]                           # the library numbers the listed cells
    pit_of={d: tocell(deps[d]['pit_cell']) for d in range(1,len(deps)) if deps[d]['lchild']==NOV}
    stats=collections.Counter()
    # 1. every cell's leaf depression
    for c in cells:
        mine=leaf[c]; theirs='O' if lab[c]==0 else pit_of.get(lab[c])
        if mine!=theirs: raise Bad(f'cell {c}: rules say {mine}, library {theirs}')
    # 2. receivers
    for c in cells:
        r=rcv[c]; r=tocell(r) if r>=0 else r
        if mask[c]==2:
            if r!=-1: raise Bad(f'ocean cell {c} has receiver')
        elif c in flat:
            k=kof[comp[c]][0]
            if k[0]==3 and c==k[1]:
                if r!=-1: raise Bad(f'pit {c} has a receiver')
            elif r==-2:
                if k[0]!=1: raise Bad(f'flat cell {c} drains out, flat not claimed by an exit')
            elif r<0 or z[r]!=z[c] or leaf[r]!=leaf[c]: raise Bad(f'flat cell {c}: receiver {r}')
        else:
            if r not in recv[c]:
                # the one freedom: another cell of the same flat, or the flat's own winner
                ok=r>=0 and z[r]==lowest[c] and leaf[r]==leaf[c] and any((m in flat and r in flat and comp[m]==comp[r]) for m in recv[c] if m>=0)
                if not ok: raise Bad(f'sloping cell {c}: receiver {r}, rules allow {recv[c]}')
                stats['recv_free']+=1
    # 2b. where position decided a cell's or a flat's depression: equal by the ground, different leaves
    if 'P' in out:
        P=out['P']; marks=P[4:]; mine=[0]*n; nflats=len({comp[c] for c in flat}); nslopes=sum(1 for c in cells if mask[c]==1 and c not in flat)
        gk=lambda k: k[:2] if k[0]==0 else k[:1]            # a place's key without its position
        def keyc(c,m):
            if mask[m]==2: return (2,m)
            if m in flat: return kof[comp[m]][0]
            return (0,lowest[m],m)
        for c in cells:
            if mask[c]!=1 or c in flat: continue
            ks=[(keyc(c,m),m) for m in nb[c] if z[m]==lowest[c]]; b=min(k for k,_ in ks)
            if len({leaf[m] for k,m in ks if gk(k)==gk(b)})>1: mine[c]=1
        open_flats=0
        for F in {comp[c] for c in flat}:
            L=z[next(iter(F))]; places=[]
            for a in F:
                for m in nb[a]:
                    if z[m]==L and m not in flat: places.append(((2,m),m) if mask[m]==2 else ((0,lowest[m],m),m))
            if not places: continue
            b=min(k for k,_ in places)
            if len({leaf[m] for k,m in places if gk(k)==gk(b)})>1:
                open_flats+=1
                for a in F: mine[a]=2
        if mine!=marks: raise Bad(f'position marks: library {marks}, rules {mine}')
        if (P[0],P[1],P[2],P[3])!=(nslopes,sum(1 for v in mine if v==1),nflats,open_flats): raise Bad(f'position counts: library {P[:4]}, rules {(nslopes,sum(1 for v in mine if v==1),nflats,open_flats)}')
        stats['cells_by_position']+=sum(1 for v in mine if v==1); stats['flats_by_position']+=open_flats
    # 2c. by which kind of exit the water leaves (networks)
    if 'K' in out:
        kind=dict(zip(cells,out['K']))
        for c in cells:
            r=rcv[c]; want=None
            if mask[c]==2: want=9
            elif lab[c]!=0: want=0
            elif r==-2: want=ex[c][1]
            elif r>=0: want=kind[tocell(r)]
            if want is None or kind[c]!=want: raise Bad(f'cell {c} leaves by {kind[c]}, should be {want}')
        out['_kind']=kind
    # 2d. the cells of each leaf in the order in which water covers them: by elevation, then by position, each once
    if 'O' in out:
        O=out['O']; m=O[0]; ocell=O[1:1+m]; ofirst=O[1+m:1+m+len(deps)+1]; olevel=O[2+m+len(deps):]
        want_cell=[]; want_first=[0]; want_level=[]
        for d in range(len(deps)):
            mine=sorted((k for k,c in enumerate(cells) if lab[c]==d and d>0), key=lambda k:(z[cells[k]],k))
            want_cell+=mine; want_first.append(len(want_cell))
            want_level+=[1 if i==0 or z[cells[mine[i-1]]]<z[cells[mine[i]]] else 0 for i in range(len(mine))]
        if (ocell,ofirst,olevel)!=(want_cell,want_first,want_level): raise Bad(f'filling order: library {ocell} {ofirst} {olevel}, by an independent sort {want_cell} {want_first} {want_level}')
        stats['cells_in_filling_order']+=m; stats['levels_of_several_cells']+=sum(1 for i in range(1,m) if olevel[i]==0 and olevel[i-1]==1)
    # 3. the tree
    N=len(deps); leaves=[None]*N; top_ok=True
    for d in range(1,N):
        D=deps[d]
        if D['lchild']==NOV:
            if D['rchild']!=NOV: raise Bad(f'dep {d}: one child')
            leaves[d]=frozenset([d])
            if not D['pit_elev']<D['out_elev']: raise Bad(f'leaf {d}: no depth, pit {D["pit_elev"]} sill {D["out_elev"]}')
        else:
            l,r=D['lchild'],D['rchild']
            if not(l<d and r<d and l!=r): raise Bad(f'dep {d}: children {l},{r}')
            for ch in(l,r):
                if deps[ch]['parent']!=d or deps[ch]['ocean_parent']: raise Bad(f'dep {d}: child {ch} does not name it')
            if deps[l]['odep']!=r or deps[r]['odep']!=l: raise Bad(f'dep {d}: children are not each other\'s odep')
            if deps[l]['out_elev']!=deps[r]['out_elev']: raise Bad(f'dep {d}: children spill at different levels')
            if deps[l]['out_elev']>D['out_elev']: raise Bad(f'dep {d}: sill below its children\'s')
            leaves[d]=leaves[l]|leaves[r]
    seen_child=collections.Counter()
    for d in range(1,N):
        D=deps[d]
        if D['parent']==NOV: raise Bad(f'dep {d} has no parent')
        if not D['ocean_parent']:
            P=deps[D['parent']]
            if d not in (P['lchild'],P['rchild']): raise Bad(f'dep {d}: parent does not hold it')
    cells_of=collections.defaultdict(list)
    for c in cells:
        if lab[c]!=0: cells_of[lab[c]].append(c)
    def sill(c,m):
        if z[c]>z[m]: return (z[c],z[m],c,m)
        return (z[m],onward[m],c if (z[c]==z[m] and c<m) else m,m)
    def root_of(l):                                     # the depression of leaf l that is linked to the ocean
        while not deps[l]['ocean_parent']: l=deps[l]['parent']
        return l
    mine_ways=set()
    for d in range(1,N):
        D=deps[d]; S=leaves[d]; cs=[c for l in S for c in cells_of[l]]
        ways=[]
        for c in cs:
            for m in nb[c]:
                if lab[m] not in S: ways.append((sill(c,m),lab[m]))
            if c in ex: ways.append(((max(z[c],ex[c][0]),ex[c][0],c,INF),0))
        if not ways: raise Bad(f'dep {d} has no way out')
        best=min(w[0] for w in ways); targets={t for s,t in ways if s==best}
        ground_ties={t for s,t in ways if s[:2]==best[:2]}
        if D['out_elev']!=best[0]: raise Bad(f'dep {d}: sill {D["out_elev"]}, lowest way out {best[0]}')
        vol=sum((best[0]-z[c])*area[c] for c in cs if z[c]<=best[0]); cnt=sum(1 for c in cs if z[c]<=best[0])
        if cnt!=D['cell_count']: raise Bad(f'dep {d}: {D["cell_count"]} cells, {cnt} at or below its sill')
        if abs(vol-D['dep_vol'])>1e-4*max(1,abs(vol)): raise Bad(f'dep {d}: volume {D["dep_vol"]}, by hand {vol}')
        oc=tocell(D['out_cell'])
        tgt=D['parent'] if D['ocean_parent'] else D['geolink']
        if D['ocean_parent']:
            if D['geolink']!=D['parent']: raise Bad(f'dep {d}: ocean link, geolink differs from parent')
            if d not in deps[tgt]['ocean_linked']: raise Bad(f'dep {d}: not in ocean_linked of {tgt}')
            if tgt!=0:
                if tgt in S: raise Bad(f'dep {d} linked into itself')
                r=root_of(tgt)
                if deps[r]['out_elev']>best[0]: raise Bad(f'dep {d}: linked to the ocean through {tgt}, which has not found it at {best[0]}')
        else:
            sib=leaves[D['odep']]
            if tgt not in sib: raise Bad(f'dep {d}: geolink {tgt} not in its sibling')
        if 'S' in out:
            want=0
            if D['ocean_parent'] and D['parent']==0:
                want=min((ex[s[2]][1] if s[3]==INF else out['_kind'][s[3]]) for s,t in ways if s==best)
            if out['S'][d]!=want: raise Bad(f'dep {d} spills by {out["S"][d]}, should be {want}')
            stats['spill_kinds_checked']+=1
        if oc==best[2] and tgt in targets: stats['own_best']+=1
        else:
            # allowed only for the second of a ring: its own best way leads to a third depression at this level
            sibd=D['odep'] if not D['ocean_parent'] else None
            if sibd is None: raise Bad(f'dep {d}: ocean link over {oc} to {tgt}; rules say over {best[2]} to {targets}')
            if any(t in leaves[sibd] for t in targets): raise Bad(f'dep {d}: way out {oc} to {tgt}; rules say over {best[2]} to {targets}')
            # then the sibling's own best must lead here, and this one goes back over the sibling's sill
            SD=deps[sibd]
            if not(D['out_cell']==SD['out_cell'] and tgt in leaves[sibd]): raise Bad(f'dep {d}: ring, but not back over the sibling\'s sill')
            stats['ring_second']+=1
        if len(ground_ties)>1: stats['way_out_left_to_position']+=1; mine_ways.add(d)
    if 'B' in out and 'P' in out:
        theirs={int(b.split()[1]) for b in out['B'] if b.split()[0]=='0'}; rings=sum(1 for b in out['B'] if b.split()[0]=='1')
        stats['lib_rings']+=rings
        if theirs!=mine_ways:
            if stats['ring_second']==0 and rings==0: raise Bad(f'ways out left to position: library {sorted(theirs)}, rules {sorted(mine_ways)}')
            stats['ways_differ_in_ring_maps']+=1
    stats['deps']+=N-1; stats['leaves']+=len(pit_of)
    return stats

def parse(lines):
    it=iter(lines); outs=[]
    for ln in it:
        if ln.startswith('ERR'): outs.append({'err':ln}); continue
        assert ln=='OK',ln
        o={}; o['L']=[int(v) for v in next(it).split()[1:]]; o['R']=[int(v) for v in next(it).split()[1:]]
        nd=int(next(it).split()[1]); D=[]
        for _ in range(nd):
            p=next(it).split()
            D.append(dict(pit_cell=int(p[0]),pit_elev=f32(float(p[1])),out_cell=int(p[2]),out_elev=f32(float(p[3])),parent=int(p[4]),odep=int(p[5]),geolink=int(p[6]),
                          lchild=int(p[7]),rchild=int(p[8]),ocean_parent=int(p[9]),cell_count=int(p[10]),dep_vol=float(p[11]),ocean_linked=[int(v) for v in p[13:]]))
        o['D']=D; ln=next(it)
        if ln.startswith('A'): o['A']=ln; o['X']=next(it); o['K']=[int(v) for v in next(it).split()[1:]]; o['S']=[int(v) for v in next(it).split()[1:]]; ln=next(it)
        if ln.startswith('P'): o['P']=[int(v) for v in ln.split()[1:]]; ln=next(it)
        if ln.startswith('O'): o['O']=[int(v) for v in ln.split()[1:]]; ln=next(it)
        nb_=int(ln.split()[1]); o['B']=[next(it) for _ in range(nb_)]
        outs.append(o)
    return outs

def gen(rng,kind):
    big=kind.startswith('big'); kind=kind[3:] if big else kind
    W=rng.randint(2,16 if big else 9); H=rng.randint(1,16 if big else 9)
    if W*H<3: W=3
    n=W*H
    if kind=='free':   z=[f32(rng.uniform(1,100)) for _ in range(n)]
    elif kind=='levels':
        L=rng.choice([2,3,4,6,12]); b=rng.randint(1,3); g=[rng.randint(1,L) for _ in range(400)]
        z=[float(g[(i//W//b)*20+(i%W)//b]+(rng.random()<0.12)) for i in range(n)]
    elif kind=='zeros': z=[rng.choice([-1.0,-0.0,0.0,0.0,-0.0,1.0,2.0]) for _ in range(n)]
    else:              z=[float(rng.randint(-3,3)) for _ in range(n)]
    mode='r'; ek=[0]*n; el=[0.0]*n
    if kind=='net' or (kind=='levels' and rng.random()<0.5):
        mode='n'; p=rng.choice([0.05,0.15,0.3]); mask=[0 if rng.random()<p else 1 for _ in range(n)]
        for i in range(n):
            if mask[i]==1 and rng.random()<rng.choice([0,0.05]): mask[i]=2
            if not mask[i]:
                ek[i]=rng.choice([0,1,1,2]); el[i]=float(rng.randint(0,7)) if kind!='net' else float(rng.randint(-3,3))
        if rng.random()<0.5:                           # a border of holes
            for i in range(n):
                if i%W in(0,W-1) or i//W in(0,H-1): mask[i]=0; ek[i]=rng.choice([0,1,2,2]); el[i]=float(rng.randint(0,5))
    else:
        s=rng.choice([0.03,0.1,0.3]); mask=[2 if rng.random()<s else 1 for _ in range(n)]; mask[rng.randrange(n)]=2
        if rng.random()<0.3:
            for i in range(n):
                if mask[i]==2: z[i]=0.0 if kind!='plain' else z[i]
    return mode,W,H,z,mask,ek,el

def main():
    dump=sys.argv[1]; seed=int(sys.argv[2]); count=int(sys.argv[3]); kinds=sys.argv[4].split(','); show=int(sys.argv[5]) if len(sys.argv)>5 else 3
    rng=random.Random(seed); maps=[gen(rng,kinds[k%len(kinds)]) for k in range(count)]
    text=[]
    for mode,W,H,z,mask,ek,el in maps:
        text.append(f'{mode} {W} {H}\n'+' '.join(repr(v) for v in z)+'\n'+' '.join(map(str,mask))+'\n'+(' '.join(map(str,ek))+'\n'+' '.join(repr(v) for v in el)+'\n' if mode=='n' else ''))
    res=subprocess.run([dump],input=''.join(text),capture_output=True,text=True)
    outs=parse(res.stdout.split('\n')[:-1])
    if len(outs)!=len(maps): sys.exit(f'{dump} answered {len(outs)} of {len(maps)} maps: {res.stderr[-300:]}')
    tot=collections.Counter(); bad=0; refused=0
    for k,((mode,W,H,z,mask,ek,el),o) in enumerate(zip(maps,outs)):
        if 'err' in o: refused+=1; continue              # a map with no way out for its water
        ex=exits_of(W,H,z,mask,ek,el) if mode=='n' else {}
        area={i:(1.0+(i%3) if mode=='n' else 1.0) for i in range(W*H)}
        try: tot.update(audit(W,H,z,mask,ex,area,o)); tot['maps '+mode]+=1
        except Bad as e:
            bad+=1
            if bad<=show:
                print('BAD',k,mode,W,H,e)
                for y in range(H): print('   ',' '.join(('~' if mask[y*W+x]==2 else '.' if not mask[y*W+x] else '')+format(z[y*W+x],'g') for x in range(W)))
                if mode=='n': print('    exits',ex)
                print('    L',o['L']); print('    R',o['R'])
                for d,D in enumerate(o['D']): print('    dep',d,{a:b for a,b in D.items() if a not in('dep_vol','cell_count')})
    print(f'RULES-CHECK seed {seed}, {",".join(kinds)}: {bad} of {len(maps)-refused} maps fail ({refused} more had no way out and were refused);',dict(sorted(tot.items())))
    # the check must have had something to check
    thin=[k for k,least in (('deps',count//2),('way_out_left_to_position',1)) if tot[k]<least and 'free' not in kinds]
    if thin: sys.exit(f'too little was checked: {thin}')
    sys.exit(1 if bad else 0)
if __name__=='__main__': main()
