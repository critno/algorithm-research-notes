from grid import Grid
from online import Height,Online
g = Grid([2,7,8,1,4,6,3,5])
for tag,w in sorted(g.words.items()):
    if tag[0]!=4: continue
    print('cell',tag,'C keys',[g.a[i] for i in w],'d',g.cuts[tag] or '-')
    for c,ps in enumerate(g.pieces):
        if tag in ps:
            p = ps[tag]
            print('  P colour','RB'[c],'start',p.start,
                  'fragments',[[g.a[g.coord(c,i)] for i in w] for w in p.fragments])
for mode in ('dyadic','episode'):
    print(mode,'height [1,8]',Online(g.a,Height,mode).query(0,7))
