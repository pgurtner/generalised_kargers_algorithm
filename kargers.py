import random
import graphviz

class Vertex:
    label: int
    in_edges: list[int]
    is_active: bool

    def __init__(self, label: int):
        self.in_edges = []
        self.label = label
        self.is_active = False

    def __str__(self) -> str:
        return f"({self.label}, in: {self.in_edges})"
    
    def __repr__(self) -> str:
        return self.__str__()

class Edge:
    left: int
    right: int

    def __init__(self, left: int, right: int):
        self.left = left
        self.right = right

    def get_other_side(self, mv: int) -> int:
        if self.left == mv:
            return self.right
        elif self.right == mv:
            return self.left
        else:
            raise Exception("mv must be incident to this multi edge")
    
    def replace_side_with(self, previous: int, new: int):
        if self.left == previous:
            self.left = new
        elif self.right == previous:
            self.right = new
        else:
            raise Exception("previous must be incident to this multiedge")


class MultiEdge:
    # undirected edge
    edge: Edge
    size: int

    def __init__(self, left: int, right: int, size: int = 1):
        self.edge = Edge(left, right)
        self.size = size

    def get_other_side(self, mv: int) -> int:
        return self.edge.get_other_side(mv)
    
    def replace_side_with(self, previous: int, new: int):
        self.edge.replace_side_with(previous, new)

    def __str__(self) -> str:
        return f"({self.edge.left}<->{self.edge.right}, #={self.size})"
    
    def __repr__(self) -> str:
        return self.__str__()

class MultiVertex:
    label: int
    members: list[int]
    size: int

    edges: list[MultiEdge]

    def __init__(self, label: int):
        self.label = label
        self.members = []
        self.edges = []
        self.size = 0
    
    def __str__(self) -> str:
        return f"m({self.label}, m:{self.members}, e:{self.edges})"
    
    def __repr__(self) -> str:
        return self.__str__()

class MultiGraph:
    vertices: list[MultiVertex]

    def __init__(self, graph: list[Vertex]):
        self.vertices = self.transform_to_undirected_multigraph(graph)

    def transform_to_undirected_multigraph(self, g: list[Vertex]) -> list[MultiVertex]:
        ml: list[MultiVertex] = []

        for v in g:
            mv = MultiVertex(v.label)
            mv.members.append(v.label)

            for pl in v.in_edges:
                me = MultiEdge(mv.label, pl)

                # make sure that later on multi edges have to be updated only once and not per node
                mv.edges.append(me)
                p = find_first_mv(ml, pl)
                p.edges.append(me)
        
            ml.append(mv)

        return ml

    def find_target_edge(self, max_mv_size: int) -> tuple[MultiVertex, MultiVertex, int]:
        # todo: implement this in a way s. th. this dummy list doesn't have to be constructed in each step (is some kind of O(n²))
        a = {(min(me.edge.left, me.edge.right), max(me.edge.left, me.edge.right)): me.size for mv in self.vertices for me in mv.edges}
        dummy_list = list(map(lambda kv: [kv[0]]*kv[1], a.items()))
        flattened_dummy_list = [x for xs in dummy_list for x in xs]

        while True:
            left, right = random.choice(flattened_dummy_list)

            a = find_first_mv(self.vertices, left)
            b = find_first_mv(self.vertices, right)

            #### check if this is a viable contraction
            me = next(me for me in a.edges if me.get_other_side(a.label) == b.label)
            size_of_new_mv = a.size + b.size + me.size
            
            if size_of_new_mv < max_mv_size:
                return a, b, size_of_new_mv


    def contract_multiedge(self, max_mv_size: int):
        a, b, size_of_new_mv = self.find_target_edge(max_mv_size)

        new_mv = MultiVertex(min(a.label, b.label))
        new_mv.members = a.members + b.members
        new_mv.size = size_of_new_mv

        for me in a.edges:
            neighbour = me.get_other_side(a.label)
            if neighbour == b.label:
                # todo: somehow store this erased multi edge for cut size minimization
                continue

            me.replace_side_with(a.label, new_mv.label)
            new_mv.edges.append(me)
        
        edges_through_a: dict[int, MultiEdge] = {me.get_other_side(new_mv.label): me for me in new_mv.edges}

        for me in b.edges:
            neighbour = me.get_other_side(b.label)

            if neighbour == a.label:
                # todo: somehow store this erased multi edge for cut size minimization
                continue
            
            if neighbour in edges_through_a:
                edges_through_a[neighbour].size += me.size
                find_first_mv(self.vertices, neighbour).edges.remove(me)
            else:
                me.replace_side_with(b.label, new_mv.label)
                new_mv.edges.append(me)
        
        self.vertices.remove(a)
        self.vertices.remove(b)
        self.vertices.append(new_mv)
    
def biased_draw (start: int, end: int, inverse_bias: float = 0.7):
    # smaller inverse_bias values result in stronger bias

    r = random.random()
    return int(start + (end - start) * (r ** inverse_bias))

def find_first_mv(l: list[MultiVertex], label: int) -> MultiVertex:
    return next(x for x in l if x.label == label)

def find_first_v(l: list[Vertex], vl: int) -> Vertex:
    return next(x for x in l if x.label == vl)


def mark_subgraph_active(l: list[Vertex], v: Vertex):
    v.is_active = True
    for pl in v.in_edges:
        p = find_first_v(l, pl)
        mark_subgraph_active(l, p)

def init_graph (N: int, I: int, O: int) -> list[Vertex]:
    l = []

    for i in range(I):
        l.append(Vertex(i))

    for i in range(I, N - O):
        # this only covers unary and binary functions, i. e. only one or two predecessors in the graph
        parent_a = biased_draw(0, i - 1)
        parent_b = biased_draw(0, i - 1)

        v = Vertex(i)
        v.in_edges.append(parent_a)
        if parent_a != parent_b:
            v.in_edges.append(parent_b)
        
        l.append(v)

    for i in range(N - O, N):
        # this only covers unary and binary functions, i. e. only one or two predecessors in the graph
        parent_a = biased_draw(0, N - O)
        parent_b = biased_draw(0, N - O)

        v = Vertex(i)
        v.is_active = True
        v.in_edges.append(parent_a)
        if parent_a != parent_b:
            v.in_edges.append(parent_b)
        
        l.append(v)

    for o in l[N - O:]:
        mark_subgraph_active(l, o)

    return list(filter(lambda v: v.is_active, l))

def plot_graph (g: graphviz.Digraph, l: list[Vertex]):
    for v in l:
        g.node(str(v.label))

        for p in v.in_edges:
            g.edge(str(p), str(v.label))
    
    g.render()

def plot_multigraph (g: graphviz.Graph, mg: MultiGraph):
    for mv in mg.vertices:
        g.node(f"{str(mv.members)}, s={mv.size}")

        for me in mv.edges:
            neighbour = me.get_other_side(mv.label)
            if mv.label < neighbour:
                neighbour_instance = find_first_mv(mg.vertices, neighbour)
                g.edge(f"{str(mv.members)}, s={mv.size}", f"{str(neighbour_instance.members)}, s={neighbour_instance.size}", label=str(me.size))

    g.render()

def transform_to_pseudo_line_graph(mg: MultiGraph, number_of_remainders: int, max_mv_size: int) -> MultiGraph:
    # cg = graphviz.Graph('multigraph_contracted_start', graph_attr={'rankdir': 'LR'}, format='pdf')
    # cg.attr(page="")
    # cg.attr(size="")
    # plot_multigraph(cg, ml)

    while len(mg.vertices) > number_of_remainders:
        mg.contract_multiedge(max_mv_size)
        # cg = graphviz.Graph(f'multigraph_contracted_{i}', graph_attr={'rankdir': 'LR'}, format='pdf')
        # cg.attr(page="")
        # cg.attr(size="")
        # plot_multigraph(cg, ml)


    # todo: implement graph width calculation
    # todo: implement cut size calculation
    # todo: check if graph actually turns into a pseudo-line graph
    # todo: implement min k-cut on pseudo-line graph

    return mg

random.seed(2)

print("Number of nodes: ")
N = 20#int(input())
print("Number of input nodes: ")
I = 3#int(input())
print("Number of output nodes: ")
O= 3#int(input())
print("Number of remaining nodes: ")
R = 5#int(input())
print("Maximum size of partitions: ")
M = N//R + 1#int(input())

l = init_graph(N, I, O)

ml = MultiGraph(l)
mg = graphviz.Graph('multigraph_original', graph_attr={'rankdir': 'LR'}, format='pdf')
mg.attr(page="")
mg.attr(size="")
plot_multigraph(mg, ml)
print(ml)

contracted_graph = transform_to_pseudo_line_graph(ml, R, M)
cg = graphviz.Graph('multigraph_contracted', graph_attr={'rankdir': 'LR'}, format='pdf')
cg.attr(page="")
cg.attr(size="")
print(contracted_graph)
plot_multigraph(cg, contracted_graph)