# Builds itineraries.routes[n].path (road-following lines) and itineraries.roads in a places.json.
# Road data: Natural Earth 10m roads (public domain), ne_10m_roads.shp/.shx/.dbf from
# https://github.com/nvkelso/natural-earth-vector/tree/master/10m_cultural, saved as /tmp/dl/roads.*
# Needs: pip install pyshp.  Run: python3 tools/build_routes.py preview/places.json
import shapefile, json, math, heapq, sys
PL = sys.argv[1]
d = json.load(open(PL))
I = d['itineraries']; byId = {p['id']: p for p in d['places'] if p.get('id')}
def dist(a, b):  # km, (lat,lon)
    dy = (a[0]-b[0])*111.2; dx = (a[1]-b[1])*111.2*math.cos(math.radians(65))
    return math.hypot(dx, dy)
r = shapefile.Reader('/tmp/dl/roads')
segs = []
for sr in r.iterShapeRecords():
    b = sr.shape.bbox
    if b[0] > -25 and b[2] < -13 and b[1] > 63 and b[3] < 66.7:
        parts = list(sr.shape.parts) + [len(sr.shape.points)]
        for i in range(len(parts)-1):
            segs.append([(p[1], p[0]) for p in sr.shape.points[parts[i]:parts[i+1]]])
EXTRA = [  # roads missing from Natural Earth, traced approximately (lat, lon)
 [(63.955,-22.66),(63.90,-22.685),(63.87,-22.68),(63.83,-22.70),(63.82,-22.66),(63.83,-22.58),(63.845,-22.47),(63.84,-22.43)],  # 425 Reykjanes
 [(63.84,-22.43),(63.88,-22.44),(63.955,-22.43)],  # 43 Grindavík
 [(63.84,-22.43),(63.84,-22.30),(63.86,-22.20),(63.89,-22.07),(63.94,-21.98),(64.04,-21.96)],  # 427/42 Krýsuvík
 [(65.073,-22.728),(65.02,-22.75),(64.98,-22.73)],  # 58 Stykkishólmur
 [(64.326,-20.121),(64.43,-19.98),(64.56,-19.86),(64.70,-19.73),(64.87,-19.56)],  # 35 Kjölur
 [(64.68,-19.73),(64.66,-19.50),(64.64,-19.27)],  # Kerlingarfjöll
 [(64.17,-19.12),(64.10,-19.10),(64.03,-19.10),(63.99,-19.06)],  # F208 Landmannalaugar
 [(63.615,-19.99),(63.64,-19.85),(63.665,-19.62),(63.68,-19.48)],  # F249 Þórsmörk
 [(64.20,-19.25),(64.40,-18.95),(64.60,-18.40),(64.73,-18.07),(65.00,-17.75),(65.25,-17.50),(65.37,-17.33),(65.55,-17.38),(65.68,-17.55)],  # F26 Sprengisandur
 [(65.62,-16.25),(65.42,-16.20),(65.19,-16.22),(65.10,-16.45),(65.04,-16.62),(65.03,-16.74)],  # F88/F910 Askja
 [(65.04,-16.62),(64.95,-16.72),(64.87,-16.83)],  # Holuhraun
 [(65.28,-15.15),(65.22,-15.22),(65.18,-15.27)],  # 923 Stuðlagil
 [(63.73,-20.18),(63.60,-20.13),(63.53,-20.12)],  # 254 Landeyjahöfn
 [(64.70,-20.87),(64.68,-20.70),(64.63,-20.43)],  # F550 Into the Glacier
]
segs += [list(e) for e in EXTRA]
key = lambda p: (round(p[0], 3), round(p[1], 3))
nodes = {}; adj = {}
def node(p):
    k = key(p); nodes.setdefault(k, p); adj.setdefault(k, {}); return k
def link(a, b, w=None):
    w = w if w is not None else dist(nodes[a], nodes[b])
    if a != b and (b not in adj[a] or adj[a][b] > w): adj[a][b] = w; adj[b][a] = w
for s in segs:
    ks = [node(p) for p in s]
    for a, b in zip(ks, ks[1:]): link(a, b)
# join segment ends that nearly touch (NE data has small gaps at junctions)
ends = set()
for s in segs: ends.add(key(s[0])); ends.add(key(s[-1]))
allk = list(nodes)
for e in ends:
    for k in allk:
        if k != e and dist(nodes[e], nodes[k]) < 1.5: link(e, k, dist(nodes[e], nodes[k]) * 1.2)
import bisect
# off-road connectors: any two road points within 10 km, penalised so real roads always win
srt = sorted(allk, key=lambda k: nodes[k][1])
lons = [nodes[k][1] for k in srt]
for i, a in enumerate(srt):
    j = i + 1
    while j < len(srt) and lons[j] - lons[i] < 0.22:
        b = srt[j]; dd = dist(nodes[a], nodes[b])
        if dd < 6 and b not in adj[a]: link(a, b, dd * 3)
        j += 1
def snap(p):
    best = min(allk, key=lambda k: dist(nodes[k], p)); return best, dist(nodes[best], p)
def sp(a, b):
    D = {a: 0}; prev = {}; q = [(0, a)]
    while q:
        dd, u = heapq.heappop(q)
        if u == b: break
        if dd > D[u]: continue
        for v, w in adj[u].items():
            nd = dd + w
            if nd < D.get(v, 1e18): D[v] = nd; prev[v] = u; heapq.heappush(q, (nd, v))
    if b not in D: return None
    out = [b]
    while out[-1] != a: out.append(prev[out[-1]])
    return [nodes[k] for k in reversed(out)]
def coords(s):
    if s.startswith('t:'): t = I['towns'][s[2:]]; return (t[1], t[2])
    p = byId[s]; return (p['lat'], p['lon'])
def simplify(pts, tol):
    if len(pts) < 3: return pts
    a, b = pts[0], pts[-1]; dm, im = 0, 0
    for i in range(1, len(pts)-1):
        p = pts[i]
        # perpendicular distance in km
        ax, ay = 0, 0; bx = (b[1]-a[1])*47; by = (b[0]-a[0])*111.2
        px = (p[1]-a[1])*47; py = (p[0]-a[0])*111.2
        L = bx*bx+by*by
        t = max(0, min(1, (px*bx+py*by)/L)) if L else 0
        dd = math.hypot(px-t*bx, py-t*by)
        if dd > dm: dm, im = dd, i
    if dm > tol: return simplify(pts[:im+1], tol)[:-1] + simplify(pts[im:], tol)
    return [a, b]
SNAP = 6  # km: farther than this from a main road, the line goes straight to the place
report = []
for n, rt in I['routes'].items():
    stops = [s for s in rt['stops'] if s.startswith('t:') and s[2:] in I['towns'] or s in byId]
    path = []; legs = []; far = []
    for a, b in zip(stops, stops[1:]):
        pa, pb = coords(a), coords(b)
        ka, da = snap(pa); kb, db = snap(pb)
        road = sp(ka, kb) if not ({a, b} <= {'t:landeyjahofn', 't:vestmannaeyjar'} or {a, b} <= {'t:brjanslaekur', 't:stykkisholmur'}) else None
        if road is not None:
            # where the shortest path takes an off-road connector, flag it
            km = sum(dist(x, y) for x, y in zip(road, road[1:]))
        leg = [pa] + (road or []) + [pb]
        if road is None: far.append((a, b, round(da), round(db)))
        leg = simplify(leg, 0.25)
        if path and path[-1] == leg[0]: leg = leg[1:]
        legs.append(len(path) + len(leg) - 1)
        path += leg
    rt['path'] = [[round(p[0], 3), round(p[1], 3)] for p in path]
    report.append((n, len(path), far))
# faint road network for the background
net = []
for s in segs:
    q = simplify(s, 0.6)
    net.append([[round(p[0], 2), round(p[1], 2)] for p in q])
I['roads'] = net
json.dump(d, open(PL, 'w'), ensure_ascii=False, separators=(',', ':'))
for x in report: print(x)
print('road pts', sum(len(s) for s in net))
