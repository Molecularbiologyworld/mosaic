"""Gene Search page — find a gene across every loaded dataset."""

import streamlit as st

from mosaic.views.gene_search import render

st.set_page_config(page_title="Gene Search", layout="wide")
render()
