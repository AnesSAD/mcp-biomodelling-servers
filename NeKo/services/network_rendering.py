"""Draw a signed network as SVG through Graphviz."""

from __future__ import annotations

from collections.abc import Iterable

MAX_DRAWN_EDGES = 600

_STYLES = {
    "stimulation": {"color": "#1a7f37", "arrowhead": "normal", "style": "solid"},
    "inhibition": {"color": "#cf222e", "arrowhead": "tee", "style": "solid"},
    "form complex": {"color": "#6e7781", "arrowhead": "dot", "style": "solid"},
}
_OTHER = {"color": "#6e7781", "arrowhead": "vee", "style": "dashed"}
_HIGHLIGHT = "#bf8700"


def render_svg(
    nodes: Iterable[str],
    edges: Iterable[tuple[int, str, str, str]],
    *,
    highlight_nodes: Iterable[str] = (),
    highlight_edges: Iterable[int] = (),
) -> str:
    """Render (number, source, target, effect) edges; edge labels are the numbers."""
    import pygraphviz

    edges = list(edges)
    if len(edges) > MAX_DRAWN_EDGES:
        raise ValueError(f"Too many edges to draw ({len(edges)} > {MAX_DRAWN_EDGES}).")
    marked_nodes, marked_edges = set(highlight_nodes), set(highlight_edges)
    graph = pygraphviz.AGraph(directed=True, strict=False, rankdir="TB")
    graph.node_attr.update(shape="box", style="rounded,filled", fillcolor="white",
                           fontname="Helvetica")
    graph.edge_attr.update(fontname="Helvetica", fontsize="10")
    for node in nodes:
        graph.add_node(node, **({"fillcolor": "#fff8c5", "color": _HIGHLIGHT, "penwidth": "2"}
                                if node in marked_nodes else {}))
    for number, source, target, effect in edges:
        style = dict(_STYLES.get(effect, _OTHER))
        if number in marked_edges:
            style["penwidth"] = "3"
            style["fontcolor"] = _HIGHLIGHT
        graph.add_edge(source, target, key=str(number), label=str(number), **style)
    return graph.draw(format="svg", prog="dot").decode()
