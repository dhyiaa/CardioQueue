"""Publication figure policy: captions hold titles, methods and caveats.

Keep axis labels, legends, panel letters and direct data labels in the artwork.
Every plotting script uses this explicit save function so rebuilds retain policy.
"""
import string
import warnings


def save_publication_figure(fig, filename, *args, **kwargs):
    import matplotlib as mpl
    mpl.rcParams['pdf.fonttype'] = 42
    mpl.rcParams['ps.fonttype'] = 42
    # Defensive cleanup also covers figures assembled by older callers.
    for text in list(fig.texts):
        text.remove()
    fig._suptitle = None
    axes = [ax for ax in fig.axes if ax.get_visible()]
    plot_axes = [ax for ax in axes if ax.axison and ax.get_label() != '<colorbar>']
    for ax in axes:
        for loc in ('left', 'center', 'right'):
            ax.set_title('', loc=loc)
    if len(plot_axes) > 1 and not getattr(fig, '_cq_final', False):
        for i, ax in enumerate(plot_axes):
            if not any(text.get_gid() == 'publication_panel_letter' for text in ax.texts):
                tag = ax.annotate(string.ascii_uppercase[i], (0, 1), xycoords='axes fraction',
                                  xytext=(-18, 12), textcoords='offset points',
                                  ha='left', va='bottom', fontsize=12, weight='bold',
                                  annotation_clip=False)
                tag.set_gid('publication_panel_letter')
    if not getattr(fig, '_cq_final', False):
        for legend in fig.legends:
            legend.set_bbox_to_anchor((.5, .005))
    # Reclaim space formerly reserved for figure titles and prose footers.
    # Figure legends occupy a small dedicated band, separate from axis labels.
    if not getattr(fig, '_publication_layout_done', False):
        rows = max(((len(legend.texts) + legend._ncols - 1) // legend._ncols for legend in fig.legends), default=0)
        bottom = .10 + .025 * (rows - 1) if rows else .015
        with warnings.catch_warnings():
            warnings.filterwarnings('ignore', message='The figure layout has changed to tight')
            fig.tight_layout(rect=(0, bottom, 1, .995), pad=1.25, w_pad=2.0, h_pad=2.0)
        fig._publication_layout_done = True
    kwargs['dpi'] = max(400, kwargs.get('dpi', 400))
    kwargs.setdefault('bbox_inches', 'tight')
    kwargs.setdefault('facecolor', 'white')
    return fig.savefig(filename, *args, **kwargs)
