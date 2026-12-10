"""Exact LVfa terminal weight for a side profile, including the three role overrides."""
import math

class Terminal:

    def __init__(self, base):
        self.base = base
        self.rect = base.api.read(base.api.DATA / 'rectangles.json.gz')
        self.foundation = base.api.F.audit(base.api.DATA)

    def mass(self, side):
        api, rect, foundation = (self.base.api, self.rect, self.foundation)
        defaults = {int(name[6:]): tuple(pair) for name, pair in side.items() if name.startswith('shared')}
        roles = {tuple(key): side['H' + str(key)] for key, _, _ in self.base.roles['exceptions']}

        class Geometry(api.V.Geometry):

            def make_node(self, key):
                node = super().make_node(key)
                if key[0] == 'h':
                    left, right = (self.nodes[key[i]] for i in (1, 2))
                    width = left.width // 5
                    for i, (mode, other, out) in enumerate(zip(key[4:], ('D', 'A'), ('A', 'D'), strict=True)):
                        addr = (width, key[1], key[2], i)
                        if mode == 'flat' and addr in roles:
                            (j, q), (oldj, oldq) = (roles[addr], defaults[width])
                            node.sizes['N'] += (q - oldq) * right.sizes[other]
                            node.sizes[out] += (j - q - oldj + oldq) * right.sizes[other]
                return node
        geo = Geometry(foundation['seed'], defaults, foundation['rules']['S3b'], rect['nodes'])
        reps = [geo.representation(r)[2] for r in rect['representations']]
        weights = [reps[i][c] for i, c in rect['tokens']]
        triples = [math.prod((weights[i] for i in triple)) for triple in rect['tail_triples']]
        tails = [sum((triples[i] for i in template)) for template in rect['templates']]
        return sum((math.prod((weights[i] for i in parent[:-1])) * tails[parent[-1]] for parent in rect['parents']))
