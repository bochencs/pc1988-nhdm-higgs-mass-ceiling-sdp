"""Exact component identities and rational mass-ceiling certificates for PC-1988."""

from itertools import combinations_with_replacement

import sympy as sp


def require(condition):
    if not condition:
        raise ValueError('certificate check failed')


def check_channels():
    fields = sp.symbols('f:8', real=True)
    first, second, third, fourth, fifth, sixth, seventh = sp.symbols('Z1:8', real=True)
    imag5, imag6, imag7 = sp.symbols('I5:8', real=True)
    charged, cosine, sine = sp.symbols('C c s', real=True)
    left, right = sp.Matrix(fields[:4]), sp.Matrix(fields[4:])
    rotation = sp.diag(*([sp.Matrix([[0, 1], [-1, 0]])]*2))
    radial, other = left.dot(left)/2, right.dot(right)/2
    real, imag = left.dot(right)/2, left.dot(rotation*right)/2
    shifted = radial-sp.S.Half
    potential = (charged*other + first*shifted**2/2 + second*other**2/2
                 + third*shifted*other + fourth*(real**2+imag**2)
                 + fifth*(real**2-imag**2) - 2*imag5*real*imag
                 + 2*(sixth*shifted+seventh*other)*real
                 - 2*(imag6*shifted+imag7*other)*imag).expand()
    vacuum = dict.fromkeys(fields, 0)
    vacuum[fields[2]] = 1
    require(all(potential.diff(field).subs(vacuum) == 0 for field in fields))
    reflection = sp.diag(*([1, -1]*4))
    real_map = dict.fromkeys((imag5, imag6, imag7), 0)
    averaged = potential.subs(real_map)
    require((potential + potential.xreplace(dict(zip(fields, reflection*sp.Matrix(fields))))
            - 2*averaged).expand() == 0)
    hessian = sp.hessian(potential, fields).subs(vacuum)
    direction = sp.Matrix([0, 0, cosine, 0, 0, 0, sine, 0])
    require(reflection*direction == direction)
    require((hessian*direction)[7] == -imag6*cosine-imag5*sine/2)
    require(hessian.subs(real_map) == (hessian+reflection*hessian*reflection)/2)
    expected = sp.diag(0, 0, first, 0, charged, charged,
                       charged+(fourth+fifth)/2, charged+(fourth-fifth)/2)
    expected[2, 6] = expected[6, 2] = sixth
    require((hessian.subs(real_map)-expected).expand().is_zero_matrix)
    step = sp.Symbol('step')
    ray = potential.subs(dict(zip(fields, sp.Matrix(list(vacuum.values()))+step*direction)))
    cubic = first*cosine**3+3*sixth*cosine**2*sine+(third+fourth+fifth)*cosine*sine**2+seventh*sine**3
    require((ray.diff(step, 3).subs(step, 0)-3*cubic).expand() == 0)

    pairs = list(combinations_with_replacement(range(8), 2))
    factors = [sp.sqrt(1+int(one == two)) for one, two in pairs]
    derivatives = {indices: potential.diff(*(fields[index] for index in indices))
                   for indices in combinations_with_replacement(range(8), 4)}
    require(len(derivatives) == 330 and len(pairs) == 36)
    full = sp.Matrix(36, 36, lambda row, col: derivatives[tuple(sorted(pairs[row]+pairs[col]))]
                     / (factors[row]*factors[col]))
    parity = sp.diag(*[reflection[one, one]*reflection[two, two] for one, two in pairs])
    matrix = full.subs(real_map)
    require((full+parity*full*parity-2*matrix).expand().is_zero_matrix)
    basis = sp.eye(36)

    def pair(one, two):
        return basis[:, pairs.index(tuple(sorted((one, two))))]

    local = list(combinations_with_replacement(range(4), 2))
    same = sp.Matrix.hstack(*(pair(one, two) for one, two in local))
    other_same = sp.Matrix.hstack(*(pair(one+4, two+4) for one, two in local))
    mixed = sp.Matrix.hstack(*((pair(one, two+4)+pair(two, one+4))/sp.sqrt(2+2*int(one == two))
                               for one, two in local))
    diagonal = same.T*matrix.diff(first)*same
    cross = same.T*matrix.diff(fifth)*other_same
    columns = []
    blocks = []
    root = sp.sqrt(2)
    for factor, off, last, count in [(1, fifth, third+fourth, 6),
                                     (1, fourth, third+fifth, 3),
                                     (3, 2*third+fourth, third+2*fourth+3*fifth, 1)]:
        space = (diagonal-factor*sp.eye(10)).col_join(cross-off.diff(fifth)*sp.eye(10))
        vectors = sp.GramSchmidt(space.nullspace(), True)
        require(len(vectors) == count)
        for vector in vectors:
            columns.extend([same*vector, other_same*vector, mixed*vector])
            channel = sp.Matrix([[factor*first, off, root*factor*sixth],
                                 [off, factor*second, root*factor*seventh],
                                 [root*factor*sixth, root*factor*seventh, last]])
            blocks.append(channel)
    antisymmetric = sp.Matrix.hstack(*((pair(one, two+4)-pair(two, one+4))/root
                                       for one, two in local if one != two))
    odd = antisymmetric.T*matrix*antisymmetric
    for value, count in [(third-fourth, 2), (third-fifth, 3), (third+2*fourth-3*fifth, 1)]:
        vectors = sp.GramSchmidt((odd.diff(fourth)-value.diff(fourth)*sp.eye(6)).nullspace(), True)
        require(len(vectors) == count)
        columns.extend(antisymmetric*vector for vector in vectors)
        blocks.extend([sp.Matrix([[value]])]*count)
    transform = sp.Matrix.hstack(*columns)
    require(transform.T*transform == sp.eye(36))
    require((transform.T*matrix*transform-sp.diag(*blocks)).expand().is_zero_matrix)
    print('PASS: complex reflection, Hessian, cubic, exact 36-state orthogonal decomposition')


def check_vacuum():
    radial, other, real, imag, shift, charged, form = sp.symbols('X y u w d C Q')
    determinant = radial*other-real**2-imag**2
    gram = (radial+sp.S.Half)*other-real**2-imag**2
    split = form-shift*determinant+shift*gram+(charged-shift/2)*other
    require((split-form-charged*other).expand() == 0)
    scale = -other/(2*determinant)
    require(sp.cancel(scale**2*determinant+scale*other/2) == 0)
    require(sp.cancel((scale**2*form+charged*scale*other)/scale**2-form+2*charged*determinant) == 0)
    for coefficient, mass in [(0, 0), (0, 1), (1, 1), (2, 1)]:
        flat = coefficient*determinant
        require(0 <= coefficient <= 2*mass)
        require(sp.hessian(flat-coefficient*determinant, (radial, other, real, imag)).is_zero_matrix)
        require((mass*other+flat-coefficient*gram-(mass-sp.Rational(coefficient, 2))*other).expand() == 0)
    print('PASS: global-vacuum decomposition and boundary scaling')


def arctan_bounds(base):
    terms = [sp.Rational((-1)**index, (2*index+1)*base**(2*index+1)) for index in range(15)]
    return sum(terms[:-1]), sum(terms)


def build(fixed):
    cosine, sine = sp.Rational(99, 101), sp.Rational(20, 101)
    mass = sp.Rational(125, 246)**2
    heavy, charged, shift, gap, limit = sp.symbols('H C d T L')
    first, second, third, fourth, fifth, sixth, seventh = sp.symbols('Z1:8')
    radial, other, real, imag = coordinates = sp.symbols('X y u w')
    form = (first*radial**2/2+second*other**2/2+third*radial*other
            +fourth*(real**2+imag**2)+fifth*(real**2-imag**2)
            +2*real*(sixth*radial+seventh*other))
    determinant = radial*other-real**2-imag**2
    vacuum = sp.hessian(form-shift*determinant, coordinates)
    step = sp.Symbol('step')
    ray = form.subs({radial: ((1+cosine*step)**2-1)/2, other: (sine*step)**2/2,
                     real: (1+cosine*step)*sine*step/2, imag: 0})
    neutral = sp.Matrix([[first, sixth], [sixth, charged+(fourth+fifth)/2]])
    equations = list((neutral-mass*sp.eye(2))*sp.Matrix([cosine, sine]))
    equations.append(neutral.trace()-mass-heavy)
    eliminate = [first, sixth, fourth]
    if fixed:
        equations.append(ray.expand().coeff(step, 3)-mass/2)
        eliminate.append(seventh)
    solution = sp.solve(equations, eliminate, dict=True)[0]
    variables = [heavy, charged, second, third, fifth]+([] if fixed else [seventh])+[shift, gap]
    blocks = [vacuum[:3, :3]]
    blocks.extend(sp.Matrix([[value]]) for value in [vacuum[3, 3]/2, shift, 2*charged-shift,
                  heavy-gap, charged-gap, neutral[1, 1]-fifth-gap, gap])
    root = sp.sqrt(2)
    scale = sp.diag(1, 1, root)
    for factor, cross, center, split in [(1, fifth, third, fourth), (1, fourth, third, fifth),
                                          (3, 2*third+fourth, third+2*fourth, 3*fifth)]:
        normalized = sp.Matrix([[first*factor, cross, root*factor*sixth],
                                [cross, second*factor, root*factor*seventh],
                                [root*factor*sixth, root*factor*seventh, center+split]])
        for sign in (-1, 1):
            blocks.extend([scale*(limit*sp.eye(3)+sign*normalized)*scale,
                           sp.Matrix([[limit+sign*(center-split)]])])
    return variables, limit, [block.subs(solution).expand() for block in blocks]


PRIMAL_SCALE = 10**12
DUAL_SCALE = 2 * PRIMAL_SCALE

FREE = (
    (10304796855050, 10304793745572, 554330727452, 11848607016770,
     -393935236542, 1797849618029, 12449854326199, 10304769457261),
    (
        (21395347738638, 588333746100, 3486916301790,
         859842601276, -34182074364, 588333747660),
        2242, 2266, 3380, 239074944462, 1173950039130, 586975020188, 3112,
        (1308, -60, -176, 1320, 186, 1282), 2174,
        (1232, 16, 56, 1226, -58, 574), 878,
        (1306, -54, -174, 1318, 182, 1270), 2180,
        (1232, 12, 56, 1226, -58, 576), 878,
        (301452037064, 293939815604, -11685423722,
         286614801612, -11394220780, 452972858), 2158,
        (602536, -601508, 195938, 601896, -195832, 64324), 874,
    ),
)

FIXED = (
    (6252298345208, 6252290011570, 198551523184, 12159801303188,
     -235026101539, 12374472121930, 6252264597136),
    (
        (49123110, 5995030898, -542671318, 731645247812, -66228668106, 5995031974),
        226, 226, 1960, 501102991978, 999264672378, 499632336300, 252,
        (214, 0, 0, 214, 0, 212), 222,
        (212, 0, 0, 212, 0, 204), 208,
        (214, 0, 0, 214, 0, 210), 222,
        (212, 0, 0, 212, 0, 204), 208,
        (256143933272, 249937653208, -5578327778,
         243881749594, -5443166804, 121485572), 224,
        (390, -186, 36, 396, -36, 212), 208,
    ),
)


def dual_matrix(data):
    """Decode scalar or row-major upper triangle, including the diagonal."""
    if isinstance(data, int):
        return sp.Matrix([[sp.Rational(data, DUAL_SCALE)]])
    top, cross, corner, center, side, bottom = data
    return sp.Matrix([[top, cross, corner], [cross, center, side],
                      [corner, side, bottom]]) / DUAL_SCALE


def pi_bounds():
    tangent = sp.Rational(1, 5)
    tiny = sp.Rational(1, 239)
    for expected in (sp.Rational(5, 12), sp.Rational(120, 119)):
        require(0 < tangent < 1)
        tangent = 2*tangent/(1-tangent**2)
        require(tangent == expected)
    require((tangent-tiny)/(1+tangent*tiny) == 1)
    low = sp.Rational('3.14159265358979')
    high = sp.Rational('3.14159265358980')
    small_low, small_high = arctan_bounds(5)
    tiny_low, tiny_high = arctan_bounds(239)
    require(low < 16*small_low-4*tiny_high < 16*small_high-4*tiny_low < high)
    require(8*high/(3*sp.Rational(20, 101)**2) < 217 and 2*(217+8*high) < 1000)
    print('PASS: Machin bracket', '3.14159265358979 < pi < 3.14159265358980')
    return low, high


def verify_pd(matrix):
    require(matrix.is_symmetric() and all(entry.is_Rational for entry in matrix))
    for size in range(1, matrix.rows+1):
        require(matrix[:size, :size].det() > 0)
    return matrix.rows


def verify(fixed, low, high):
    variables, limit, blocks = build(fixed)
    point, duals = FIXED if fixed else FREE
    require(len(point) == len(variables) and len(duals) == len(blocks) == 20)
    require(sorted(block.rows for block in blocks) == [1]*13 + [3]*7)
    witness = dict(zip(variables, (sp.Rational(value, PRIMAL_SCALE) for value in point)))
    expression = variables[-1]
    primal_count = dual_count = 0
    for block, data in zip(blocks, duals):
        dual = dual_matrix(data)
        require(dual.shape == block.shape)
        primal_count += verify_pd(block.subs(witness).subs(limit, 8*low))
        dual_count += verify_pd(dual)
        expression += (dual * block.subs(limit, 8*high)).trace()
    require(primal_count == dual_count == 34)
    polynomial = sp.Poly(expression, *variables, domain=sp.QQ)
    require(polynomial.total_degree() <= 1)
    slack = 1000*sum(abs(polynomial.coeff_monomial(symbol)) for symbol in variables)
    upper = polynomial.TC()+slack
    lower = witness[variables[-1]]
    start, end = (615111, 615114) if fixed else (789685, 789688)
    require(start**2 < 246000**2*lower < 246000**2*upper < end**2)
    print('k_lambda:', '1' if fixed else 'free', '| 20 blocks, 34 + 34 positive minors')
    print(f'{lower} <= T_max <= {upper}; residual allowance: {slack}')
    print(f'PASS: {start//1000}.{start%1000:03} < ceiling/GeV < {end//1000}.{end%1000:03}')


if __name__ == '__main__':
    check_channels()
    check_vacuum()
    bracket = pi_bounds()
    for fixed_cubic in (False, True):
        verify(fixed_cubic, *bracket)
