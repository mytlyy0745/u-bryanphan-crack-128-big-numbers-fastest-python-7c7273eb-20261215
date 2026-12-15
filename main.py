"""Fastest Python factorer: Miller-Rabin + Pollard p-1 + Pollard-Brent.

Reads the single /input/<id>.in file (N, then N integers in [2, 2^62-1])
and writes prime factors, non-decreasing, space separated, one line per
integer, to /output/<id>.out.  Standard library only, deterministic.
"""
from math import gcd, isqrt
from os import listdir

# Primes up to 1000, for extracting the small factors a gcd reveals.
_SMALL = (2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127,131,137,139,149,151,157,163,167,173,179,181,191,193,197,199,211,223,227,229,233,239,241,251,257,263,269,271,277,281,283,293,307,311,313,317,331,337,347,349,353,359,367,373,379,383,389,397,401,409,419,421,431,433,439,443,449,457,461,463,467,479,487,491,499,503,509,521,523,541,547,557,563,569,571,577,587,593,599,601,607,613,617,619,631,641,643,647,653,659,661,673,677,683,691,701,709,719,727,733,739,743,751,757,761,769,773,787,797,809,811,821,823,827,829,839,853,857,859,863,877,881,883,887,907,911,919,929,937,941,947,953,967,971,977,983,991,997)
# Product of all primes up to 10000 (primorial), as hex.  One C-level
# gcd(n, _PRIMORIAL) tests divisibility by every prime <= 10000 at once;
# measured ~8 us, versus ~65 us for a Python trial-division loop to 10000
# and ~25 us for Pollard rho to find a factor near 10000.
_PRIMORIAL = int(
    '1dcf29f2b1860c4bea4dfa821fc7e38f0beed4d59b3408ff58c66bb21b2c758c7f7e2075a5011bd8244e7e056f5a74c244cb'
    'bd11a995980395503d3b2f143911e6c9573e8c385322a64ba44059905202ab85661ec426b084b4353d3f9cd3f69d5039256a'
    '9e18dd4ee79144d354c0f3552577defab15b11ab1b1b1b2e354d97d433ef6b5b658a6f67093fe0d07594b978c0a3feb90081'
    '6da9117b72fcf798114365311acba13bd5e3b4b0727bb0b1af41cae11777e2dd1999fda0e9963a42a43566e4e51988673942'
    'a699a1d28f910c105b2e8554da9a54a07bc691fc5a5a073dee773d30645958644cc509ba78c6f3ecc4214e6871728f26ba5f'
    '9815d57acac2ea80c90ddcb85a7623dcfb9de3f86f52a254fcc35bc590b60d7b7c042fc18d706124b19e9ce36350140758df'
    '8781b499fa96fb415fa9bb07d3bb3f9f403bf615a9b872b25648d19cdea9fc929d9f4a56914496d5c8629c969b468e8ac6d1'
    '96fcfe1286f8877afd579d6aa3a4f8cf056a8158753578a21a49a4af92df820233831b6fe2b14e765c863c0de31f7f9343bc'
    '80c8c4a2f0b81c8d1a0f300c3b2cb1e60771d93a6066a3e953afe74c13e2bce8c81a90e26f8c02fd62e97cb6d6aee8368a01'
    '60cc430d4f06ad38f72d213b2d0571f6b6d0536de7c96906784213ccc29fd7f66c09518def64216d08aa9233495148ec6aa3'
    '5d6be8e03dae39a7cbc3fdf18dad8254f0e30c3c6bd950e1348ca870d0892f3307a1ebd0bf5203f1408327e7ac7ef60e9eaf'
    'b6b06c4049f76028af618d0996c27d24bff070059ea2601751ef26219e6692754d23f8a2689bfc16b49ac73b5cdbc3a7e5b7'
    '5f0b035b187541f960b0362196b2d4087b8d2dad1210b042abdc00c098274ef91e3061c78af54081c6d619515c68e0f1db37'
    'ecdaba44b6a8381014f7b9dd2215c907a2428e85fe558f8a88a4bd8a89ca70398cc1192326717eb51056b18c4e6b1136a5e4'
    '39e1e160e8138326d57608edae1d3625d80a4f66848b71a7f54c626efd2a725aaa977fb6d597c563901bcb577bca18f7521f'
    '96cf30343e46cd0e98f561d17981117223dd110136530b3c1676cf144ad6e70dcf14cc1c5ff8b89978b54d394d77e42d8301'
    '415c650c53d7d897488d5364dfdae96a73907dcaa3650b36e75f6932f9b674202ea6a6ab3cc40e883aea56d4dcd31d5ee368'
    'da9bca70b27d1b94ede3971c446950bf80e6504a9de7dd826f6d2be7c121910724fbc8ece9633bb916252089ce7201db5ba9'
    '54623ecdab08ddf5e9950544514254918dc2a49c567b42db698ea7c2494e1b321851eac1618642d5d02d54729393824355f2'
    'b44193ff173ebd181ebae4646d033a00ce65fcadaefee0d621ea9af6d0ee374bed57d3c2924b8887008a4d4b04890079044c'
    'b932dce5b079845f2d6e9a3ecdc42602d5a25ce9268b32c8541fa322a8d8bf5a76795a72f29b8dd9d34b0c0cee332ac91158'
    '31264b59dbbd32a087df61f085f4cfad765341410e11d5bce76a4430a6a789facc1bfb46dc5412e1fad589c491e0ba4be2f2'
    '95685af2afcd6d8d49f804aa8bb585dc3d34da2f9d5857134567438d0ab4e62f254c40eab21274931344e6d31c608a4060ef'
    '2b6da6e0966ff163b5d26f1f69bea023ac2c1607879baddb116e92ea6cd4ff9376b42ff09c3110f8f7893eb5def1e9cfa8e6'
    '88070c78178fdb719774d00287afb693ac06596162b41a5bec947ebb13fe1f54fa2c8212d73b46ec39987fa5269a2ce5132f'
    'c10a42a75c799499c9590503c00939c305f3fa0e744071dfad63e01c66ee82921f91dd0abaa60bb95507ce8b777053578f39'
    '2b02d4f8bea970907ab229152dc98112840808c16a27140cb2dc9544ea2fc015c6e99c3fe31b76a218932958fff4e35df359'
    '0fb4086ce054c212a4c4f521428fc79b877268490dd1b5f833561ecd9b623723d4f30b488bd1908e81cf571484d7e9c28c47'
    '2c15d8144efe1332c5beb3f5e10d573e8c0fd15ea1fde15f728ff39f92af4c6e56520f5d45cff480f07b430574813a8cab73'
    'd8608a962a8b48e71bc6a0059cff41f1438524da8beb07b0ed4e07ab32e3b00f362d2991f6b7db8c6029f07bb62728391310'
    'bb906e2feff20b67612c444f1ec641f42477d4f12a3f87042f00262ef637a96c465c1d32951cf44349a794f66395ebcbc46e'
    'c40381f8f3a8605741f3c7849d469e51983a9d09e9dca379d7f4105abb2906342d3fbb7b3a68fa4d6db0ff83efac965af772'
    '0b7949c3eb52dd2654165f1430955a0f540dc7b79d3dc2112af74004a7a856ee3d854446f3a4d594ec22486745cd1fbc9f4e'
    '36827b491bd9452971d780dc37a8590f2efb03619f7df79497aeb8ef8d1d7af0f576758004d9aa573a5d6571a57097741d4e'
    '552c46dec2a4ef0660b7471957fc4da8a780ab3e401eeac9e79a4ef2f72098f16129affdd72db08e38af3a2ee0fcca56242b'
    '11d5cf8a76bc1b9ac4c518dde57fb8c53680e0099eb459196197104a4d2649ecf35166', 16)
# Product of all primes up to 1000, for the cheap pre-Miller-Rabin screen
# (~1 us): most uniform/smooth inputs have a factor <= 1000.
_PRIMORIAL_1000 = int('be0f0c31d0243c3e18b15e7eb8fd4a97f3ae4a5a61753efe596658ed204dbc89152cce4f6d45ff31e75e47af0d9ee0769cc2359ed51b3d07670fa3841bfb1ab25c81a32286bc76a00d1099cda6579441ac501c02fc26f0af5f8cc3be08a0bf94463ca1907448cce8674a9e295c0ae0e69e87c82733ac3152cbb92ef1bcbd031323b19855bf71377f659746fb77fab5061f6f26bf8cac3eb81bfac313af73f48414820594f2bbfa1772ed42696', 16)
# Pollard p-1 exponent: product over primes p <= 1000 of the largest
# prime power p^e <= 10000 (1549 bits).  One C-level pow(2, _PM1, n)
# plus a gcd splits n whenever a prime factor p has p-1 dividing the
# exponent; measured on 360 semiprimes with both factors near 2^31 it
# split 9.2% of them for ~0.33 ms each, versus ~20 ms for rho, so it
# runs once before rho on large composites (gate in _factor).
_PM1 = int('1eeaf5b1b41ea1dd44df8637d16d6f03d4d27a3f7f9bac9361bed7cf3818fe1f890d7046b117e108c48f75bc55e0c5850712fdd46ec8537c113cbf5b7126a199d99f982f63d657966a752fec15149a200325686ec6785350d4234b8220bea6a53eaef21f96f313c57d8d9957a0f108e5f1de280aa148e90f08f85727514ff8dcb6a4f7d104341169892a5f80f6e5b484e42217f4998c43af072dd77446e699a86894de7bb056f6604468140efdd6e709ba8944636daa835971cf6b19985ba4222000', 16)

def _is_prime(n):
    """Deterministic primality for n < 2^62 (n odd, no factor <= 1000
    unless n itself is small; callers guarantee n > 1)."""
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    # Bases (2, 7, 61) are deterministic below 4,759,123,141; the first
    # five prime bases below 2,152,302,898,747 and the first six below
    # 3,474,749,660,383 (those bounds are the smallest strong
    # pseudoprimes to those base sets, hence the strict inequalities);
    # the seven Sinclair bases are deterministic below 2^64.  Tiering
    # saves two modular exponentiations for primes below ~2^41, which
    # are common as cofactors.  Sequential testing means most
    # composites fail on base 2 alone.
    if n < 4759123141:
        bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    elif n < 3474749660383:
        bases = (2, 3, 5, 7, 11, 13)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    for a in bases:
        if a >= n:
            a %= n
            if a == 0:
                continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _rho(n):
    """Pollard rho with Brent cycle search; returns a nontrivial factor
    of composite n.  Deterministic: polynomial x^2 + c with c = 1, 2, ...
    and start 2, retrying with the next c if a run collapses to n.
    Differences are accumulated in batches of 128, eight at a time before
    a modular reduction (measured ~7% faster than reducing every step),
    with one gcd per batch."""
    c = 1
    while True:
        y = 2
        r = 1
        g = 1
        x = ys = 0
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r:
                ys = y
                m = 128 if r - k > 128 else r - k
                q = 1
                mm = m // 8 * 8
                for _ in range(0, mm, 8):
                    y = (y * y + c) % n
                    d1 = x - y
                    y = (y * y + c) % n
                    d2 = x - y
                    y = (y * y + c) % n
                    d3 = x - y
                    y = (y * y + c) % n
                    d4 = x - y
                    y = (y * y + c) % n
                    d5 = x - y
                    y = (y * y + c) % n
                    d6 = x - y
                    y = (y * y + c) % n
                    d7 = x - y
                    y = (y * y + c) % n
                    q = q * d1 * d2 * d3 * d4 * d5 * d6 * d7 * (x - y) % n
                for _ in range(m - mm):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                if g != 1:
                    break
                k += m
            r *= 2
        if g != n:
            return g
        # Batch contained both factors; replay it one step at a time.
        g = 1
        while g == 1:
            ys = (ys * ys + c) % n
            g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1


def _factor(n, out):
    """Append the prime factors of n > 1 to out (unsorted)."""
    while True:
        if n == 1:
            return
        # Screen for a prime factor <= 1000 in one gcd.  The gcd is the
        # squarefree kernel of the small part; extract its primes by
        # trial division of the (small) gcd, then divide n by each prime
        # as often as it occurs (handles smooth numbers / prime powers).
        g = gcd(n, _PRIMORIAL_1000)
        if g > 1:
            if g == n and _is_prime(n):
                out.append(n)
                return
            gg = g
            for p in _SMALL:
                if p * p > gg:
                    break
                if gg % p == 0:
                    while gg % p == 0:
                        gg //= p
                    while n % p == 0:
                        n //= p
                        out.append(p)
            if gg > 1:
                p = gg  # prime: no divisor <= sqrt(gg) was found
                while n % p == 0:
                    n //= p
                    out.append(p)
            continue
        # No factor <= 1000: n < 1000^2 would now be prime.
        if n < 1000000:
            out.append(n)
            return
        # Perfect square (prime squares would otherwise cost rho
        # ~sqrt(p) steps, e.g. p > 2^28): one C isqrt.
        r = isqrt(n)
        if r * r == n:
            sub = []
            _factor(r, sub)
            out.extend(sub)
            out.extend(sub)
            return
        if _is_prime(n):
            out.append(n)
            return
        # Composite, no factor <= 1000.  One gcd against the primorial
        # to 10000 reveals a factor in (1000, 10000] if present.
        g = gcd(n, _PRIMORIAL)
        if 1 < g < n:
            # Factor g itself (its primes lie in (1000, 10000]); the
            # recursive call strips them via rho/Miller-Rabin, then we
            # divide each distinct prime out of n with multiplicity.
            sub = []
            _factor(g, sub)
            for p in set(sub):
                while n % p == 0:
                    n //= p
                    out.append(p)
            continue
        # Perfect cube (prime cubes with p > 10000; smaller p was
        # already extracted by the primorial gcd above, so n > 10^12
        # here): float cube root is within a few units at this size;
        # verify exactly.
        if n > 1000000000000:
            r = round(n ** (1.0 / 3.0))
            for cand in (r - 2, r - 1, r, r + 1, r + 2):
                if cand > 1 and cand * cand * cand == n:
                    sub = []
                    _factor(cand, sub)
                    out.extend(sub)
                    out.extend(sub)
                    out.extend(sub)
                    return
        # Pollard p-1, one shot: cheap in C (pow + gcd) and splits
        # ~9% of hard semiprimes outright (see _PM1).  Gated to
        # n >= 2^44, below which rho's worst case (~sqrt(n) steps)
        # is already comparable to the pow.  g == 1 or g == n (both
        # factors caught at once) falls through to rho.
        if n >= 17592186044416:
            g = gcd(pow(2, _PM1, n) - 1, n)
            if 1 < g < n:
                _factor(g, out)
                n //= g
                continue
        d = _rho(n)
        _factor(d, out)
        n //= d


def main():
    name = listdir('/input')[0]
    with open('/input/' + name, 'rb') as fh:
        data = fh.read().split()
    nums = [int(tok) for tok in data[1:1 + int(data[0])]]
    cache = {}
    lines = []
    for n in nums:
        line = cache.get(n)
        if line is None:
            out = []
            _factor(n, out)
            out.sort()
            line = ' '.join(map(str, out))
            cache[n] = line
        lines.append(line)
    out_name = name.rsplit('.', 1)[0] + '.out'
    with open('/output/' + out_name, 'w') as fh:
        fh.write('\n'.join(lines) + '\n')


if __name__ == '__main__':
    main()
