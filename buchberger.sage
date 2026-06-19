# return leading monomial
def lm(f):
    return f.monomials()[0]

# return leading coefficient
def lc(f):
    return f.lc()

# return leading term
def lt(f):
    return lc(f) * lm(f)

def lcm_monomials(f, g):
    R = f.parent()
    
    f_exp = f.exponents()[0]
    g_exp = g.exponents()[0]
    
    result_exp = [max(a, b) for a,b in zip(f_exp, g_exp)]

    result = R(1)
    for var, e in zip(R.gens(), result_exp):
        result *= var^e
    
    return result

def reduce_by_polynomials(f, G):
    R = f.parent()
    p = f
    r = R(0)

    while p != 0:
        i = 0
        divisionoccurred = False
        while i < len(G) and divisionoccurred == False:
            if R.monomial_divides(lt(G[i]), lt(p)):
                p = p - R.monomial_quotient(lt(p), lt(G[i]), coeff=True) * G[i]
                divisionoccurred = True
            else:
                i = i + 1

        if divisionoccurred == False:
            r = r + lt(p)
            p = p - lt(p)

    return r
        
def spoly(f, g):
    R = f.parent()

    first_term = R.monomial_quotient(lcm_monomials(lm(f), lm(g)), lt(f), coeff=True) * f 
    second_term = R.monomial_quotient(lcm_monomials(lm(f), lm(g)), lt(g), coeff=True) * g
    
    return first_term - second_term
    
def buchberger(F):
    D = []
    for i in range(len(F)):
        for j in range(i+1, len(F)):
            if i != j:
                D.append((F[i], F[j]))

    G = list(F)
    while len(D) != 0:
        C = D.pop(0)
        h = reduce_by_polynomials(spoly(C[0], C[1]), G)
        if h != 0:
            for f in G:
                D.append((f, h))
            G.append(h)
        
    return G

if __name__=='__main__':
    R.<x,y> = PolynomialRing(QQ, order='deglex')
    F = [x^2+y^2 - 5, x*y+y^2-6]
    
    G = buchberger(F)
    
    print(f'F = {F},\nGroebner basis of F = {G}')