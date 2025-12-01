from enum import Enum
from typing import Generic, TypeVar, Tuple
import random
import graphviz
import os
import math

T = TypeVar('T', bound="Vertex")
U = TypeVar('U', bound="Edge")

class EdgeType(Enum):
    VERTEX = 1
    EDGE = 2

class Vertex(Generic[U]):
    label: int
    edges: list[U]

    is_active: bool

    def __init__(self, label: int):
        self.label = label
        self.edges = []
        self.is_active = False

    def __str__(self) -> str:
        return f"({self.label}, neighs: {[e.get_other_side(self).label for e in self.edges]})"
    
    def __repr__(self) -> str:
        return self.__str__()

class Edge(Generic[T]):
    neighbours: tuple[T, T]
    type: EdgeType
    vertex_label: int
    split_multivertex: 'MultiVertex | None'

    def __init__(self, left: T, right: T, type: EdgeType, vertex_label: int = -1):
        self.neighbours = (left, right)
        self.type = type
        self.vertex_label = vertex_label
        self.split_multivertex = None

    # this must not change the order of vertices
    def get_other_side(self, v: T) -> T:
        left, right = self.neighbours
        if left == v:
            return right
        elif right == v:
            return left
        else:
            raise Exception("v must be incident to this edge")

    # this must not change the order of vertices
    def replace_side_with(self, previous: T, new: T):
        left, right = self.neighbours

        if left == previous:
            left = new
        elif right == previous:
            right = new
        else:
            raise Exception("previous must be incident to this edge")

        self.neighbours = (left, right)

VertexEdge = Edge[Vertex]

class DirectedEdge(Edge[Vertex]):
    source: Vertex
    sink: Vertex

    def __init__(self, source: Vertex, sink: Vertex, type: EdgeType, vertex_label: int = -1):
        super().__init__(source, sink, type, vertex_label)
        self.source = source
        self.sink = sink
    
    def replace_side_with(self, previous: Vertex, new: Vertex):
        left, right = self.neighbours

        if left == previous:
            left = new
            self.source = new
        elif right == previous:
            right = new
            self.sink = new 
        else:
            raise Exception("previous must be incident to this edge")

        self.neighbours = (left, right)

class MultiVertex(Vertex['MultiEdge']):
    edges: list['MultiEdge']
    number_of_original_edges: int
    number_of_original_vertices: int

    def __init__(self, label: int):
        super().__init__(label)
        self.number_of_original_edges = 0
        self.number_of_original_vertices = 0

    def __str__(self) -> str:
        return f"m({self.label}, e:{self.edges})"
    
    def __repr__(self) -> str:
        return self.__str__()


class MultiEdge(Edge[MultiVertex]):
    neighbours: tuple[MultiVertex, MultiVertex]
    hole_rate: float
    total_hole_length: int
    contraction_size: int

    number_of_evals: int

    # really needs all member edges, original vertices for hole_rate and original edges for the size
    members: list[VertexEdge]
    # the higher the better
    evaluation: float

    def __init__(self, left: MultiVertex, right: MultiVertex, edge: VertexEdge):
        super().__init__(left, right, EdgeType.EDGE)
        self.evaluation = 0
        self.hole_rate = -1
        self.total_hole_length = -1
        self.contraction_size = -1
        self.members = [edge]
        self.number_of_evals = 0
    
    # TODO: this can be computed alongside other function calls and therefore be reduced to O(1)
    @property
    def number_of_original_edges(self):
        return len(list(filter(lambda e: e.type == EdgeType.EDGE, self.members)))

    def update_evaluation (self, total_edge_number: int, number_of_cuts: int):
        self.number_of_evals += 1
        size_limit_tolerance = 1.2
        max_partition_size = total_edge_number / (number_of_cuts + 1) * size_limit_tolerance

        contraction_size = self.neighbours[0].number_of_original_edges + self.neighbours[1].number_of_original_edges + self.number_of_original_edges

        # compute (total size of all gaps) / (total size of the interval)
        vertex_edges = list(filter(lambda e: e.type == EdgeType.VERTEX, self.members))
        assert all(map(lambda e: e.vertex_label >= 0, vertex_edges))

        vertices = list(map(lambda e: e.vertex_label, vertex_edges))
        if len(vertices) <= 1:
            self.total_hole_length = 0
        else:
            # TODO this can be setup and updated alongside other computations to avoid multiple sortings
            vertices.sort()
            total_gap_size = 0

            for i in range(len(vertices) - 1):
                a = vertices[i]
                b = vertices[i + 1]
                assert b > a

                gap = b - a - 1
                total_gap_size += gap
            
            self.total_hole_length = total_gap_size
        

        if contraction_size > max_partition_size:
            self.evaluation = -math.inf
            if self.total_hole_length > 0:
                print(f"removed {self.total_hole_length}")
            return
        else:
            if self.total_hole_length > 0:
                print(f"kept {self.total_hole_length}")



        self.evaluation = self.total_hole_length**2 + len(self.members)
        #self.evaluation = -self.total_hole_length + len(self.members)**2

        #print(f"{len(self.members)}, {1-hole_rate}, {1-contraction_rate} -> {self.evaluation}")

    def __str__(self) -> str:
        return f"({self.neighbours[0].label}<->{self.neighbours[1].label}, #={self.number_of_original_edges})"
    
    def __repr__(self) -> str:
        return self.__str__()


class MultiGraph:
    vertices: list[MultiVertex]
    contraction_selection_heap: list[MultiEdge] # TODO
    graph_size: int # currently number of original edges is used as the graph size
    original_vertex_amount: int
    #partition_max_size: int

    def __init__(self, graph: list[Vertex]):#, min_cut_distance_percentage: float):
        self.contraction_selection_heap = []
        self.vertices, self.graph_size, self.original_vertex_amount = self.transform_to_undirected_edgeonly_multigraph(graph)
        #self.partition_max_size = int(self.graph_size * min_cut_distance_percentage)

    def transform_to_undirected_edgeonly_multigraph(self, g: list[Vertex[DirectedEdge]]) -> tuple[list[MultiVertex], int, int]:
        edge_graph = transform_to_edgeonly_graph(g)
        ml: list[MultiVertex] = []

        total_edge_count = 0
        total_vertex_count = 0

        for v in edge_graph:
            mv = MultiVertex(v.label)

            in_edges = [e for e in v.edges if v == e.sink]
            true_edge_count = len([e for e in in_edges if e.type == EdgeType.EDGE])
            total_edge_count += true_edge_count
            total_vertex_count += len(in_edges) - true_edge_count

            for e in in_edges:
                mu = find_first_vertex_by_label(ml, e.source.label)

                me = MultiEdge(mu, mv, e)

                mv.edges.append(me)
                mu.edges.append(me)
            
            ml.append(mv)

        return ml, total_edge_count, total_vertex_count

    def find_target_edge(self) -> MultiEdge:
        if not self.contraction_selection_heap:
            raise ValueError("can't contract singleton graph")

        # TODO self.contraction_selection_heap should be possible to keep up to date in O(log(n)) by updating it alongside the contractions
        self.contraction_selection_heap.sort(key=lambda e: e.evaluation)
        return self.contraction_selection_heap.pop()
    
    def contract_multiedge(self, number_of_cuts: int):
        target_edge = self.find_target_edge()
        #print(f"contracting {target_edge}")
        u, v = target_edge.neighbours

        new_mv = MultiVertex(min(u.label, v.label))
        new_mv.number_of_original_edges = u.number_of_original_edges + v.number_of_original_edges + target_edge.number_of_original_edges
        new_mv.number_of_original_vertices = u.number_of_original_vertices + v.number_of_original_vertices + (len(target_edge.members) - target_edge.number_of_original_edges)

        for me in u.edges:
            neighbour = me.get_other_side(u)
            if neighbour == v:
                if me != target_edge:
                    raise ValueError("found more than one multi edge between two multivertices")
                continue

            me.replace_side_with(u, new_mv)
            new_mv.edges.append(me)
        
        edges_through_u: dict[MultiVertex, MultiEdge] = {me.get_other_side(new_mv): me for me in new_mv.edges}

        for me in v.edges:
            neighbour = me.get_other_side(v)

            if neighbour == u:
                if me != target_edge:
                    raise ValueError("found more than one multi edge between two multivertices")
                continue

            if neighbour in edges_through_u:
                edges_through_u[neighbour].members = edges_through_u[neighbour].members + me.members
                find_first_vertex_by_label(self.vertices, neighbour.label).edges.remove(me)
                self.contraction_selection_heap.remove(me)
            else:
                me.replace_side_with(v, new_mv)
                new_mv.edges.append(me)

        for me in new_mv.edges:
            me.update_evaluation(self.graph_size, number_of_cuts)
        
        self.vertices.remove(u)
        self.vertices.remove(v)
        self.vertices.append(new_mv)

    def generalised_karger(self, number_of_cuts: int) -> tuple[list[MultiVertex], list[MultiEdge]]:
        # init edge evaluations and contraction selection structure
        for mv in self.vertices:
            for me in mv.edges:
                mu = me.get_other_side(mv)
                if mv.label < mu.label: # do this only once per edge
                    me.update_evaluation(self.graph_size, number_of_cuts)
                    self.contraction_selection_heap.append(me)

        while len(self.vertices) > number_of_cuts + 1:
            self.contract_multiedge(number_of_cuts)
            self.plot("single_contraction")
        
        partitions = self.vertices
        cut = self.contraction_selection_heap # todo this heavily relies on the contraction selection structure and implicitly enforces that the structure wasn't edited in the meanwhile

        return partitions, cut
    
    def assess_generalised_karger_cut (self, partitions: list[MultiVertex], cut: list[MultiEdge]):
        total_vertex_amount = self.original_vertex_amount
        total_edge_amount = self.graph_size

        total_partition_vertices = 0
        total_partition_edges = 0
        
        print(f"|V| = {total_vertex_amount}, |E| = {total_edge_amount}")
        print(f"#partitions = {len(partitions)}")
        print(f"sizes of each partition (#original vertices, #original edges): ", end="")
        for p in partitions:
            total_partition_vertices += p.number_of_original_vertices
            total_partition_edges += p.number_of_original_edges
            print(f"{p.number_of_original_vertices, p.number_of_original_edges} ", end='')
        print("")

        total_cut_edges = 0
        total_cut_vertices = 0
        total_hole_length = 0
        print(f"metrics for each cut multiedge:")
        for me in cut:
            print("====================")
            num_edges = me.number_of_original_edges
            num_vertices = len(me.members) - num_edges

            hole_length = me.total_hole_length

            print(", ".join(map(lambda e: str(e.vertex_label), filter(lambda e: e.type == EdgeType.VERTEX, me.members))))

            print(f"#edges = {num_edges}")
            print(f"#vertices = {num_vertices}")
            print(f"length of holes = {hole_length}")
            print(f"evaluation = {me.evaluation}")

            total_cut_edges += num_edges
            total_cut_vertices += num_vertices
            total_hole_length += hole_length

        print("====================")
        print("====================")
        print(f"total #cut edges = {total_cut_edges} ({total_cut_edges / total_edge_amount})")
        print(f"total #cut vertices = {total_cut_vertices} ({total_cut_vertices / total_vertex_amount})")
        print(f"total length of holes = {total_hole_length}")

        if total_edge_amount == (total_cut_edges + total_partition_edges) and total_vertex_amount == (total_cut_vertices + total_partition_vertices):
            print("no edges and vertices lost :)")
        else:
            print("!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!")
            print("lost some vertices or edges :(")
    
    def plot(self, name: str):
        g = graphviz.Graph(name, graph_attr={'rankdir': 'LR'}, format='pdf')
        g.attr(page="")
        g.attr(size="")

        for mv in self.vertices:
            g.node(f"{mv.label}, s={mv.number_of_original_edges}")

            for me in mv.edges:
                neighbour = me.get_other_side(mv)
                if mv.label < neighbour.label:
                    g.edge(f"{mv.label}, s={mv.number_of_original_edges}", f"{neighbour.label}, s={neighbour.number_of_original_edges}", label=f"{me.evaluation}, {me.number_of_original_edges}")

        g.render(os.path.join('plots', name))

def plot_graph(l: list[Vertex[DirectedEdge]]):
    g = graphviz.Digraph('graph', graph_attr={'rankdir': 'LR'}, format='pdf')
    g.attr(page="")
    g.attr(size="")

    for v in l:
        g.node(str(v.label))

        in_edges = [e for e in v.edges if v == e.sink]

        for e in in_edges:
            u = e.get_other_side(v)

            g.edge(str(u.label), str(v.label))

    g.render(os.path.join('plots', 'graph'))

def flatten_list(l: list[list[Vertex[VertexEdge]]]) -> list[Vertex[VertexEdge]]:
    return [x for xs in l for x in xs]

def find_first_vertex_by_label (list: list[T], label: int) -> T:
    return next(x for x in list if x.label == label)

def biased_draw (start: int, end: int, inverse_bias: float = 0.7):
    # smaller inverse_bias values result in stronger bias

    r = random.random()
    return int(start + (end - start) * (r ** inverse_bias))

def transform_to_edgeonly_graph (g: list[Vertex[DirectedEdge]]) -> list[Vertex[DirectedEdge]]:
    eg: list[Vertex[DirectedEdge]] = []

    for v in g:
        # TODO this requires that the first half of the edges contains the in edges (or the first part of them) (really? or is this also acceptable?)
        left = Vertex[DirectedEdge](2*v.label)
        right = Vertex[DirectedEdge](2*v.label + 1)

        edges_left_half = v.edges[:len(v.edges)//2]
        edges_right_half = v.edges[len(v.edges)//2:]

        for e in edges_left_half:
            e.replace_side_with(v, left)
            left.edges.append(e)          
    
        for e in edges_right_half:
            e.replace_side_with(v, right)
            right.edges.append(e)

        # TODO this probably needs v.label to deduce the actual cut in the end
        # TODO can left and right be MultiVertex instances or do they have to be Vertex instances?
        middle_edge = DirectedEdge(left, right, EdgeType.VERTEX, v.label)
        left.edges.append(middle_edge)
        right.edges.append(middle_edge)

        eg.append(left)
        eg.append(right)

    return eg

def mark_subgraph_active(v: Vertex[DirectedEdge]):
    v.is_active = True

    in_edges = [e for e in v.edges if v == e.sink]

    for e in in_edges:
        neighbour = e.source
        mark_subgraph_active(neighbour)

def init_graph (N: int, I: int, O: int) -> list[Vertex[DirectedEdge]]:
    l: list[Vertex[DirectedEdge]] = []

    for i in range(I):
        l.append(Vertex[DirectedEdge](i))

    for i in range(I, N - O):
        # this only covers unary and binary functions, i. e. only one or two predecessors in the graph
        parent_a = l[biased_draw(0, i - 1)]
        parent_b = l[biased_draw(0, i - 1)]

        v = Vertex[DirectedEdge](i)
        e1 = DirectedEdge(parent_a, v, EdgeType.EDGE)
        v.edges.append(e1)
        parent_a.edges.append(e1)
        if parent_a != parent_b:
            e2 = DirectedEdge(parent_b, v, EdgeType.EDGE)
            v.edges.append(e2)
            parent_b.edges.append(e2)
        
        l.append(v)

    for i in range(N - O, N):
        # this only covers unary and binary functions, i. e. only one or two predecessors in the graph
        parent_a = l[biased_draw(0, N - O)]
        parent_b = l[biased_draw(0, N - O)]

        v = Vertex[DirectedEdge](i)
        v.is_active = True
        e1 = DirectedEdge(parent_a, v, EdgeType.EDGE)
        v.edges.append(e1)
        parent_a.edges.append(e1)
        if parent_a != parent_b:
            e2 = DirectedEdge(parent_b, v, EdgeType.EDGE)
            v.edges.append(e2)
            parent_b.edges.append(e2)

        l.append(v)

    for o in l[N - O:]:
        mark_subgraph_active(o)

    active_graph = list(filter(lambda v: v.is_active, l))

    return active_graph

def print_directed_graph (g: list[Vertex[DirectedEdge]]) -> str:
    s = "["
    for v in g:
        s += f"({v.label}, in: ["
        in_edges = [str(e.source.label) for e in v.edges if e.sink == v]
        s += ', '.join(in_edges)
        s += "]), "
    s += "]"
    return s

random.seed(6)

print("Number of nodes: ")
N = 400#int(input())
print("Number of input nodes: ")
I = 4#int(input())
print("Number of output nodes: ")
O= 10#int(input())
print("Number of cuts: ")
K = 3#int(input())
# print("Maximal distance percentage between cuts: ")
# D = 1/(K + 1) * 1.1#int(input())

g = init_graph(N, I, O)
print(g)
plot_graph(g)
mg = MultiGraph(g)
mg.plot("initial_multigraph")
partitions, cut = mg.generalised_karger(K)
mg.plot("single_contraction")
mg.assess_generalised_karger_cut(partitions, cut)

####################
# some design decisions
# graph distances are actually graph sizes, namely numbers of edges
# this seems like the most accuraty metric for computational effort for these graph partitions when computing their Jacobians in the end
####################

# TODO
# add edge evaluations
# select target edges by evaluations
# add number of cuts as parameter