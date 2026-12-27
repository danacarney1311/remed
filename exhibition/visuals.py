"""Shared publication masthead and figure styling for the standalone viewers."""
from pathlib import Path
import streamlit as st

CHARCOAL, PURPLE, SOFT = "#302937", "#8457A5", "#B6A1D1"
WORDMARK = """<div class="word">
<svg width="35" height="36" viewBox="0 0 36 36" aria-hidden="true">
<path d="M5 11 L16 5 L27 11 V24 L16 30 L5 24 Z M27 11 L34 7 M16 30 V36 M9 13 V22" stroke="#896BAA" stroke-width="1.7" fill="none"/>
<g fill="#48245F"><circle cx="16" cy="5" r="3.1"/><circle cx="5" cy="24" r="3.1"/><circle cx="27" cy="11" r="3.1"/></g></svg>
<div>Re<span>Med</span></div></div>"""


def masthead(sample, extra=None):
    css = (Path(__file__).resolve().parents[1] / "app/style.css").read_text(encoding="utf8")
    if extra:
        css += extra.read_text(encoding="utf8")
    st.html(f"<style>{css}</style>")
    st.html(f"""<div class="banner">{WORDMARK}
    <div class="brandline">Investigating the reliability of AI-driven drug repurposing</div>
    <div class="sample">{sample}</div></div>""")


def plot(fig, height=315, legend=True):
    fig.update_layout(
        template="plotly_white", height=height,
        margin=dict(l=8, r=14, t=46 if legend else 12, b=9),
        font=dict(family="Segoe UI, Arial, sans-serif", size=13, color=CHARCOAL),
        showlegend=legend,
        legend=dict(orientation="h", y=1.02, yanchor="bottom", x=0, font_size=13),
        hoverlabel=dict(bgcolor="white", font_color=CHARCOAL, bordercolor=SOFT),
        paper_bgcolor="white", plot_bgcolor="white",
        colorway=[CHARCOAL, PURPLE, SOFT, "#77717D"])
    axes = dict(automargin=True, gridcolor="#EAE5EF", zerolinecolor="#B6ACBF",
                tickfont=dict(color="#514A59"), title_font_size=14)
    fig.update_xaxes(**axes)
    fig.update_yaxes(**axes)
    st.plotly_chart(fig, theme=None, width="stretch",
                    config={"displayModeBar": False, "scrollZoom": False})
