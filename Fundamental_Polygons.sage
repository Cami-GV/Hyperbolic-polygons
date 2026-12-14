"""
Tools to draw fundamental polygons of Fuchsian groups of signature (0; m, n, 2)
in the Poincare unit disc.

Convention: every function acts on the open unit disc  D = {z : |z| < 1}  with the
Poincare metric  ds = 2|dz| / (1 - |z|^2).  A Mobius transformation is stored as a
2x2 complex matrix [[a, b], [c, d]] and acts as  z -> (a*z + b) / (c*z + d);
the matrix is only defined up to a non-zero scalar factor.

The file has four blocks:
  1. Hyperbolic geometry  (points, distances, angles, geodesics, polygons)
  2. Group manipulations  (GAP through libgap: generating vectors, presentations)
  3. The group as matrices (word in the generators -> Mobius matrix)
  4. Class of fundamental polygons (ties 1-3 together for one finite group)
"""

from collections import Counter

# ---------------------------------------------------------------------------
# 1. Hyperbolic geometry functions
# ---------------------------------------------------------------------------

def apply_mobius(M: matrix, z: complex) -> complex:
    """
    Image of the point z under the Mobius transformation given by the matrix M.

    Input:  M = [[a, b], [c, d]] (2x2 matrix), z (complex number).
    Output: (a*z + b) / (c*z + d).
    """
    return (M[0][0] * z + M[0][1]) / (M[1][0] * z + M[1][1])


def apply_translation(c: complex, z: complex) -> complex:
    """
    Apply to z the automorphism of the disc that sends the point c to 0:

        T_c(z) = (z - c) / (1 - conj(c) * z).

    It is an isometry of the hyperbolic plane. Its inverse is T_{-c}, i.e.
    apply_translation(-c, .).
    """
    return (z - c) / (1 - c.conjugate() * z)


def apply_rotation(c: complex, a: float) -> matrix:
    """
    Matrix of the hyperbolic rotation of the given angle (radians, counter-
    clockwise) about the point c of the disc.

    It is the conjugate  T_{-c} o R_a o T_c , where R_a(z) = exp(i*a)*z is the
    Euclidean rotation of angle a about 0 and T_c is apply_translation(c, .).

    Input:  c (complex number, the center), a (real number, the angle).
    Output: a 2x2 matrix over CC representing the rotation as a Mobius map.
    """
    c = CDF(c)
    w = CDF(cos(a), sin(a))
    q = abs(c) ** 2
    return Matrix(CC, [[w - q, c * (1 - w)],
                       [-c.conjugate() * (1 - w), 1 - w * q]])


def dist(x: complex, y: complex) -> float:
    """
    Hyperbolic distance between x and y for the metric ds = 2|dz|/(1-|z|^2).

    Algorithm: map x to 0 with T_x. The geodesic from 0 to a = T_x(y) is the
    Euclidean segment [0, a], whose hyperbolic length is
    log((1 + |a|) / (1 - |a|)).
    """
    a = abs(apply_translation(CDF(x), CDF(y)))
    return float(log((1 + a) / (1 - a)))


def geodesic(x: complex, y: complex, color=(0, 0, 1), samples=100) -> plot:
    """
    Plot of the geodesic segment between x and y (default color: blue).

    Parametrization: with a = T_x(y), the segment is  t -> T_{-x}(t * a),
    t in [0, 1]  (image under the inverse of T_x of the Euclidean segment
    [0, a]). The curve is sampled at `samples + 1` equally spaced values of t.

    Output: a Sage Graphics object without axes.
    """
    x, y = CDF(x), CDF(y)
    a = apply_translation(x, y)
    points = []
    for k in range(samples + 1):
        p = apply_translation(-x, (k / samples) * a)
        points.append((p.real(), p.imag()))
    return line(points, rgbcolor=color, axes=False)


def draw_polygon(points: list, colors=None) -> plot:
    """
    Graphics object of the hyperbolic polygon whose vertices are the elements
    of the list `points` (consecutive vertices are joined by geodesic sides,
    the last one with the first).

    `colors`: optional list with one rgb color per side; default: blue for
    every side.
    """
    n = len(points)
    if colors is None:
        colors = [(0, 0, 1)] * n
    edges = [geodesic(points[k], points[(k + 1) % n], colors[k])
             for k in range(n)]
    return sum(edges, Graphics())


def rotate_polygon(vertices: list, mobius: matrix) -> list:
    """
    Image of a polygon under a Mobius transformation of the disc.

    Input:  the list of vertices and the 2x2 matrix `mobius`.
    Output: the list of transformed vertices.

    Mobius transformations map geodesics to geodesics and preserve angles, so
    drawing the transformed vertices with draw_polygon gives the image
    polygon.
    """
    return [apply_mobius(mobius, v) for v in vertices]


def _check_signature_mn2(Sig: list):
    """
    Internal check: sig must be [m, n, 2] with 1/m + 1/n < 1/2 (hyperbolic case).
    Raises ValueError otherwise; returns nothing when sig is valid.
    """
    if len(Sig) != 3 or Sig[2] != 2:
        raise ValueError("The signature must have the form [m, n, 2]")
    if QQ(1) / sig[0] + QQ(1) / sig[1] >= QQ(1) / 2:
        raise ValueError("Signature (0; %s, %s, 2) is not hyperbolic: "
                         "1/m + 1/n must be < 1/2" % (Sig[0], Sig[1]))


def genus(Sig: list, id: list) -> Integer:
    """
    Genus of the surface S on which a finite group G of GAP identifier `id`
    acts with signature (h; m_1, ..., m_k).
    It is computed via the Riemann-Hurwitz formula for the branched covering 
    p: S -> S/G:

        2 g(S) - 2 = |G| * [ 2 h - 2 + sum_{j} (1 - 1/m_j) ].

    Input:  
    - Sig = [h, [m, n, 2]], h = genus of the quotient orbifold S/G,
    - id = [order, index], the identifier of G in the GAP SmallGroup library
    Output: the genus of S as a Sage Integer.

    Raises ValueError (via _check_signature_mn2) if [m, n, 2] is not a valid
    hyperbolic signature.
    """
    h, sig = Sig[0], Sig[1]
    _check_signature_mn2(sig)
    g = 1 + id[0] * (h - 1)
    for k in sig:
        g = g + id[0] * (k - 1) / (2 * k)
    return Integer(g)


def vertices_mn2(Sig: list) -> list:
    """
    Vertices of the fundamental quadrilateral for a Fuchsian group of signature
    (0; m, n, 2).

    The quadrilateral has vertices 0, r, z0, z1 (counterclockwise) with interior
    angles 2pi/m at 0, pi/2 at r, 2pi/n at z0 and pi/2 at z1.
    It is the union of two mirror-image triangles (0, r, z0) and (0, z1, z0)
    with angles pi/m at 0, pi/2 at r (resp. z1) and pi/n at z0.

    Input:  Sig = [m, n, 2] with 1/m + 1/n < 1/2.
    Output: [0, r, z0, z1] as complex numbers (CDF).

    Reference: Hyperbolic trigonometry (Anderson, Hyperbolic Geometry, 2005).
    """
    _check_signature_mn2(Sig)
    a = RDF(pi) / Sig[0]
    b = RDF(pi) / Sig[1]
    r = sqrt((cos(b) - sin(a)) / (cos(b) + sin(a)))
    R = sqrt(cos(a + b) / cos(a - b))
    z0 = CDF(R * cos(a), R * sin(a))
    z1 = CDF(r * cos(2 * a), r * sin(2 * a))
    return [CDF(0), CDF(r, 0), z0, z1]


def draw_polygon_mn2(Sig: list) -> plot:
    """
    Graphics object of the fundamental quadrilateral for a group action with
    signature (0; m, n, 2).
    """
    return draw_polygon(vertices_mn2(Sig))


def rotations_mn2(Sig: list) -> list:
    """
    Matrices [A, B] of the two elliptic generators of the Fuchsian group of
    signature (0; m, n, 2), sig = [m, n, 2]:

        A : rotation of angle 2pi/m about 0  (order m),
        B : rotation of angle 2pi/n about z0 (order n).

    A sends the side [0, r] to [0, z1] (and r to z1);
    B sends [z0, z1] to [z0, r] (and z1 to r).
    Hence A*B fixes z1 and is an involution.

    The generators A, B, A*B satisfy the relation F1*F2*F3 = 1,
    which is the condition used to search for a generating vector 
    in a finite quotient (see generating_vectors).
    """
    _check_signature_mn2(Sig)
    z0 = vertices_mn2(Sig)[2]
    A = apply_rotation(0, 2 * RDF(pi) / Sig[0])
    B = apply_rotation(z0, 2 * RDF(pi) / Sig[1])
    return [A, B]


# ---------------------------------------------------------------------------
# 2. Group manipulations (GAP via libgap)
# ---------------------------------------------------------------------------

def fp_group(id):
    """
    Finitely presented (simplified) version of a finite group.

    Input:  id = [order, index], the identifier in the GAP SmallGroups library.
    Output: a GAP FpGroup isomorphic to SmallGroup(order, index), with the
            presentation simplified by GAP.
    """
    G = libgap.SmallGroup(id[0], id[1])
    G = libgap.IsomorphismFpGroup(G).Image()
    return libgap.IsomorphismSimplifiedFpGroup(G).Image()


def sig_order_elements(G, Sig):
    """
    Candidates for the entries of a generating vector of a group with
    signature Sig.

    Input:  G (GAP finite group), Sig (list of the orders m_1, ..., m_k).
    Output: a list of k lists; the j-th one contains all elements of G of
            order Sig[j].
    """
    by_order = {}
    for g in libgap.Elements(G):
        by_order.setdefault(int(libgap.Order(g)), []).append(g)
    return [list(by_order.get(int(s), [])) for s in Sig]


def _generating_tuples(G, candidates: list, prefix=()):
    """
    Internal generator behind generating_vectors and with_sig_generators.

    Builds tuples (g_1, ..., g_k), g_j taken from candidates[j], with
    g_1 * ... * g_k = 1 and generating G. 
    The last entry is not searched: it is forced to be (g_1 ... g_{k-1})^{-1}; 
    only its order and whether it generates G together with the others are checked.

    Input: 
    - G (GAP finite group)
    - candidates (list of lists, as returned by sig_order_elements), 
        prefix (already-fixed initial entries, internal use only).
    Output: a generator of valid tuples.
    """
    if len(candidates) == 1:
        if not candidates[0]:
            return
        last = libgap.One(G)
        for g in prefix:
            last = last * g
        last = libgap.Inverse(last)
        # every element of candidates[0] has the same order
        if libgap.Order(last) == libgap.Order(candidates[0][0]):
            gens = prefix + (last,)
            if libgap.Size(libgap.Subgroup(G, list(gens))) == libgap.Size(G):
                yield gens
    else:
        for g in candidates[0]:
            yield from _generating_tuples(G, candidates[1:], prefix + (g,))


def generating_vectors(G, sig_order: list, accumulated=None) -> list:
    """
    All generating vectors of G compatible with a signature.

    Input:  
    - G (GAP finite group)
    - sig_order = sig_order_elements(G, sig)
    - accumulated = optional list of already fixed initial entries.
    Output: 
        list of lists [g_1, ..., g_k] with g_j of order sig[j],
            g_1 * ... * g_k = 1 and <g_1, ..., g_k> = G.

    Usage: generating_vectors(G, sig_order_elements(G, sig))

    Warning: the number of candidates grows quickly with |G|; for a group
    where only one generating vector is needed, use with_sig_generators
    instead, which stops at the first one found.
    """
    return [list(t) for t in _generating_tuples(G, sig_order, tuple(accumulated or ()))]


def with_sig_generators(G, Sig):
    """
    Group K isomorphic to G whose generators F1, ..., Fk are a generating
    vector of G with the orders of the signature and product F1*...*Fk = 1.

    Input:  G (GAP finite group), sig (list of orders).
    Output: GAP FpGroup K. The first generating vector found is used 
    (the search stops at the first tuple found).
    Raises ValueError if G has no such generating vector, i.e. G does not act
    with signature (0; sig).
    """
    candidates = sig_order_elements(G, Sig)
    gens = next(_generating_tuples(G, candidates), None)
    if gens is None:
        raise ValueError("The group has no generating vector with signature %s" % (Sig,))
    return libgap.IsomorphismFpGroupByGenerators(G, list(gens)).Image()


def reduction(G, elements: list) -> list:
    """
    Expresses each element of `elements` as a word in the generators that
    were fixed for G.

    Input:  
    - G (GAP group, it must be the FpGroup returned by with_sig_generators)
    - elements (list of elements of G).
    Output: list with the GAP factorization (word) of each element.
    """
    reduced = []
    for elem in elements:
        reduced.append(libgap.Factorization(G, elem))
    return reduced


# ---------------------------------------------------------------------------
# 3. The group as matrices
# ---------------------------------------------------------------------------

def group_of_rotations_mn2(K, sig):
    """
    Mobius matrices attached to the elements of the finite group K.

    Input:  K = with_sig_generators(G, sig) (generators F1, F2, F3),
            sig = [m, n, 2].
    Output: list of 2x2 matrices, in the same order as libgap.Elements(K)
            (the first one is the identity).

    Each generator is sent to a rotation: F1 -> A, F2 -> B, F3 -> A*B,
    with A, B coming from rotations_mn2; A*B coincides with its inverse as a
    Mobius map, as required by F1*F2*F3 = 1.

    Every element of K is a word in the generators; its matrix is the product
    of the corresponding matrices, read from GAP's extended representation.

    Note: K is a quotient of the Fuchsian group, so each matrix is the image
    of a *chosen* word, i.e. one representative of the class of the element.
    """
    A, B = rotations_mn2(sig)
    generators = [A, B, A * B]
    matrices = []
    for element in libgap.Elements(K):
        word = libgap.ExtRepOfObj(libgap.UnderlyingElement(element)).sage()
        I = identity_matrix(CC, 2)
        for k in range(0, len(word), 2):
            I = I * generators[int(word[k]) - 1] ** int(word[k + 1])
        matrices.append(I)
    return matrices


# ---------------------------------------------------------------------------
# 4. Fundamental polygons
# ---------------------------------------------------------------------------

class Fundamental_polygon_mn2:
    """
    A finite group acting with signature (0; m, n, 2), together with the
    tiling of the Poincare disc by the images of its fundamental quadrilateral.

    From a GAP SmallGroup identifier and a signature, builds a quotient K
    with a chosen generating vector (F1, F2, F3) of that signature, the
    corresponding rotation matrices, and the |K| copies of the fundamental
    quadrilateral obtained by applying each matrix to its vertices.
    """

    def __init__(self, id, Sig):
        """
        Input: 
        - id = [order, index], the GAP SmallGroup identifier of the
               acting group G
        - Sig = [m, n, 2], the signature.

        Builds and stores: 
        - K = with_sig_generators(fp_group(id), sig), a group isomorphic
        to G with generators F1, F2, F3 of orders m, n, 2 and product 1
        - vertices of the basic quadrilateral
        - Mobius matrix of every element of K (group_of_rotations_mn2).
        """
        self.GAP_id = id
        self.sig = Sig
        self.group = with_sig_generators(fp_group(id), Sig)
        self.group_relations = libgap.RelatorsOfFpGroup(self.group)
        self.group_elements = libgap.Elements(self.group)

        self.basic_vertices = vertices_mn2(Sig)
        self.rotations = group_of_rotations_mn2(self.group, Sig)
        self.vertices = [rotate_polygon(self.basic_vertices, M) for M in self.rotations]

        #Pairs (g, list) with g an element in G and list the vertices 
        #   of the corresponding tile 
        self.elem_tile = [(self.group_elements[k], self.vertices[k]) 
                          for k in range(len(self.group_elements))]

        self.group_x = libgap.GeneratorsOfGroup(self.group)[0]
        self.group_y = libgap.GeneratorsOfGroup(self.group)[1]
        self.group_z = libgap.GeneratorsOfGroup(self.group)[2]

    def draw(self):
        """
        Graphics object with all |K| copies of the fundamental quadrilateral,
        superimposed (the full tiling built so far).
        """
        return sum([draw_polygon(v) for v in self.vertices])

    # --- Work in progress --- #
    
    # to obtain the elements of a dictionary: dict.items()
    def adjacent_edges(self) -> list:
        """
        Pairs of distinct tiles whose vertex sets share exactly two points,
        i.e. candidate pairs of tiles glued along a common edge.

        Output: list of pairs (vert_i, vert_j) of 4-vertex lists of adjacent
                tiles. This only flags candidates from shared vertices. 
                
        Warning: it does not check that the shared points are consecutive in
                both lists (i.e. that they really bound a common edge) nor
                deduplicate the surface's gluing pattern.
        """
        adjacents = []
        for i in range(len(self.vertices)):
            for j in range(i + 1, len(self.vertices)):
                common = sum(1 for p in self.vertices[i]
                             if any(abs(p - q) < 1e-8 for q in self.vertices[j]))
                if common == 2:
                    adjacents.append((self.vertices[i], self.vertices[j]))
        return adjacents

    def boundary_tiles(self) -> list:
        '''
        Interior tiles are adjacent to four tiles,
        so the boundary ones appers less frequent in 
        adjacent_edges()
        '''
        full_list = []
        for pair in self.adjacent_edges():
            full_list += [pair[0], pair[1]]
        count = Counter(full_list)
        exterior = []
        for elem in count:
            if count.get(elem) != 4:
                exterior.append(elem)
        return exterior