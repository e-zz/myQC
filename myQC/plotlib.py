
# %%
from matplotlib import pyplot as plt, ticker as mticker
plt.rc('text', usetex=True)
plt.rc('font', family='serif')
# plt.rcParams["mathtext.fontset"] = "cm"

def plot(
    fig_ax=None,
    i=None,
    x=None,
    js=None,
    ls=None,
    xtickLabels = None,
    label="ADAPT-VQE",
    xlabel="Iteration",
    ylabel=r"$\langle H \rangle$ (energy)",
    scale="linear",
    second_scale=None,
    second_scale_base=1,
    target=None,
    aux=None,
    legend_loc = "inside",
    figsize=(4, 3),
    fname=None,
):
    '''
    aux: auxilary lines, a dictionary of the form:
        ```
        dict = {"y": [(target, linestyle, text_style)], "x": [(target, linestyle)]}
        ```
    legend_loc: str = "outside below", "outside right", "inside"
    '''
    # exact_i = sol.observables[0][0].real

    if fig_ax is not None:
        fig, ax1 = fig_ax
    else:
        fig, ax1 = plt.subplots(figsize=figsize)

    # plt.figure(figsize=(4, 3))

    if scale == "log":
        ax1.set_yscale("log")

    # add another set of y axis labels in certain scale, which is the percentage of the difference over the base

    if i is not None:
        if x is None:
            x = range(len(i))
        ax1.plot(
                x,
            i,
            label=label[0],
            marker=".",
        )
    ax1.set_xlabel(xlabel)
    ax1.set_ylabel(ylabel)
    
    if xtickLabels is not None:
        # ax1.set_xticks(range(len(xtickLabels)))
        ax1.set_xticklabels(xtickLabels)

    if js is not None:
        if ls is None:
            ls = [{}] * len(js)

        for j, lbl,ls_dict in zip(js, label, ls):
            default_ls = {"ls": "-", "marker": "."}
            ls_dict = {**default_ls, **ls_dict}
            if x is None:
                _x = range(len(j))
            else:
                _x = x

            ax1.plot(
                _x,
                j,
                label=lbl,
                **ls_dict,
            )
        # ax1.plot(iterations, exact_h_exp_val, label="Exact", linestyle="--")
    if target is not None:
        ax1.axhline(
            y=target,
            color="black",
            linestyle="--",
            label="Exact",
        )
        
    ax1.tick_params(axis='x', which='both', direction='in')
    ax1.tick_params(axis='y', which='both', direction='in')

    if aux is not None:
        for target, ls, ts in aux.get("y", []):
            ax1.axhline(y=target, **ls)
            ax1.text(
                0.98,
                target,
                ts.get("label", ""),
                va="bottom",
                ha="right",
                # bbox=dict(facecolor="w", alpha=0.5),
                transform=ax1.get_yaxis_transform(),
            )
        for target, ls in aux.get("x", []):
            ax1.axvline(target, **ls)
            ax1.text(
                target,
                1.02,
                ls.get("label", ""),
                va="bottom",
                ha="center",
                # bbox=dict(facecolor="w", alpha=0.5),
                transform=ax1.get_xaxis_transform(),
            )

    if second_scale == "percentage":
        ax2 = ax1.twinx()
        ax2.set_yscale("log")

        # Set the tick locations and labels of the second y-axis manually
        # all_data = np.array([*i, *j])
        # all_data = np.abs(all_data) # there are negative values in the data
        # data_range = np.array([min(all_data), max(all_data)])
        # print(data_range)
        print(ax1.get_ylim())
        ax2_ticks_mags = [i for i in range(-12, 0)]
        #   for i in range(int(np.floor(np.log10(data_range[0]))), int(np.ceil(np.log10(data_range[1]))))
        ax2_ticks = [10**i * second_scale_base for i in ax2_ticks_mags]
        ax2_ticks_labels = [f"$10^{{{i}}}$" for i in ax2_ticks_mags]

        # ax2_ticks = ax1.get_yticks()
        print(ax2_ticks)
        ax2.set_yticks(ax2_ticks)
        ax2.set_yticklabels(ax2_ticks_labels)
        # ax2.set_ylim(ax1.get_ylim() / second_scale_base * 100)

        ax2.set_ylabel("$E_{err}/E$")
        ax2.set_ylim(ax1.get_ylim())

    # ax1.legend(loc="upper right")
    # ax1.legend()
    if legend_loc == "outside below":
        ax1.legend(bbox_to_anchor=(0.5, -0.15), loc='upper center', ncol = 5)
    elif legend_loc == "outside above":
        ax1.legend(bbox_to_anchor=(0.5, 1.15), loc='upper center', ncol = 2)
    elif legend_loc == "outside right":
        ax1.legend(bbox_to_anchor=(1.05, 1), loc='upper left', ncol = 1)
    elif legend_loc == "inside":
        ax1.legend()
    
    return fig, ax1

def plot_cmp(**kwargs):
    fig, _ = plot(**kwargs)
    if "fname" in kwargs:
        fig.savefig(
            kwargs["fname"],
            bbox_inches="tight")


import numpy as np
def plot_converge(
    i, label="ADAPT-VQE", ylabel=r"$\langle H \rangle$ (energy)", target=None, scale = 'linear', second_scale = None, second_scale_base = 1,
    fname = None
):
    # exact_i = sol.observables[0][0].real

    fig, ax1 = plt.subplots(figsize=(4, 3))
    iterations = np.arange(len(i))

    # plt.figure(figsize=(4, 3))
    
    if scale == 'log':
        ax1.set_yscale('log')
        

    ax1.plot(
        iterations,
        i,
        label=label,
        marker=".",
    )
    # ax1.plot(iterations, exact_h_exp_val, label="Exact", linestyle="--")
    ax1.set_xlabel("Iteration index")
    ax1.set_ylabel(ylabel)

    if target is not None:
        ax1.axhline(
            y=target,
            color="black",
            linestyle="--",
            label="Exact",
        )

    if second_scale == 'percentage':
        ax2 = ax1.twinx()
        ax2.set_yscale('log')

        # Set the tick locations and labels of the second y-axis manually
        ax2_ticks_mags = [ i for i in range(-12, 1,1) ]
                    #   for i in range(int(np.floor(np.log10(data_range[0]))), int(np.ceil(np.log10(data_range[1]))))
        ax2_ticks = [ 10**i*second_scale_base for i in ax2_ticks_mags ]
        ax2_ticks_labels = [ f'$10^{{{i}}}$' for i in ax2_ticks_mags ]

        # ax2_ticks = ax1.get_yticks()
        print(ax2_ticks)
        ax2.set_yticks(ax2_ticks)
        ax2.set_yticklabels(ax2_ticks_labels)
        # ax2.set_ylim(ax1.get_ylim() / second_scale_base * 100)

        ax2.set_ylabel('$E_{err}/E$')
        ax2.set_ylim(ax1.get_ylim())
    # plt.show()
    ax1.legend(loc="upper right")
    if fname is not None:
        fig.savefig(
            fname,
            bbox_inches ="tight"
                    )

def enlarge_plot(ax,factor = 0.1, scale="linear", axis = 'y'):
    '''Add a percentage of the range to the axis limit. 
    When factor is negative, the range is reduced.
    
    param:
    ax: matplotlib.axes.Axes
    factor: float (percentage to enlarge the range e.g. 0.1 for 10% extra space on each side)
    axis: str ('y' or 'x')
    '''
    # enlarge y-scale by percentage
    if axis == "y":
        limit = ax.get_ylim()
    else:
        limit = ax.get_xlim()
        
    if scale == "log":
        limit = np.log10(limit)
    axis_range = limit[1] - limit[0]
    new_limit = (
        limit[0] - axis_range * factor,
        limit[1] + axis_range * factor
    )
    print(limit, new_limit)
    if scale == "log":
        new_limit = 10 ** np.array(new_limit)
    if axis == "y":
        ax.set_ylim(new_limit)
    else:
        ax.set_xlim(new_limit)

panel_markers = ('(a)', '(b)', '(c)', '(d)', '(e)', '(f)', '(g)', '(h)', '(i)', '(j)', '(k)', '(l)', '(m)', '(n)', '(o)', '(p)', '(q)', '(r)', '(s)', '(t)', '(u)', '(v)', '(w)', '(x)', '(y)', '(z)')
def subplots_marker(axs, mode = "append", xy=(0.1, 0.1), labels=None, text_option={}, **kwargs):
    if labels is None:
        labels = panel_markers
    elif mode == "append":
        labels = [f"{label} {text}" for text, label in zip(labels, panel_markers[:len(labels)])]

    axs = axs.flatten()
    
    for ax, label in zip(axs, labels):
        ax.text(*xy, label, transform=ax.transAxes, **text_option)

def xticks_evenly_put(axs) :
    "Try to put xticks evenly with proper gap. When the x-axis range is larger than 4 multiple of s, s is the gap."
    sub = lambda x: x[1] - x[0]
    for ax in axs.flatten():
        for s in (25, 20,10,5,4,2,1):
            if sub(ax.get_xlim()) >= 4 * s:
                break
        ax.xaxis.set_major_locator(mticker.MultipleLocator(s))

def keep_bottom_xlabel(axs):
    "Remove x-labels for all but the bottom subplots."
    for ax in axs[:-1].flatten():
        ax.set_xlabel('')

def keep_left_ylabel(axs):
    "Remove y-labels for all but the left subplots."
    if axs.ndim > 1:
        col = axs[:,1:]
        for ax in col.flat:
            ax.set_ylabel('')
    else:
        axs[0].set_ylabel('')

def get_xcenter(axs):
    tl, br = axs[0,0].get_position(), axs[-1,-1].get_position()
    x0 = tl.x0
    x1 = br.x0 + br.width
    print(tl.x0, br.x1, br.width)
    print(x0, x1)
    return (x0 + x1) / 2

def y_limit_unifier(axs):
    "Set the y-limits of all subplots to be the same."
    y_min = min([ax.get_ylim()[0] for ax in axs.flatten()])
    y_max = max([ax.get_ylim()[1] for ax in axs.flatten()])
    for ax in axs.flatten():
        ax.set_ylim(y_min, y_max)

class AxesFormatter():
    def __init__(self, fig, axs):
        self.fig = fig
        self.axs = axs
        self.pos = AxesPosition(axs)
    
    def text_per_row(self, text, text_option = {}, **kwargs):
        print(kwargs)
        for ax, pos in zip(self.axs[:,0], self.pos.row(**kwargs)):
            self.fig.text(*pos, text, **text_option)


class AxesPosition():
    def __init__(self, axs):
        self.axs = axs
        tl, br = axs[0,0].get_position(), axs[-1,-1].get_position()
        print(axs[0,0], axs[-1,-1])
        x0 = tl.x0
        x1 = br.x1
        self.x = {
            "left": x0,
            "center": 0.5,
            "right": x1,
        }
        self.y = {
            "top": axs[0,0].get_position().y1,
            "center": (axs[0,0].get_position().y1 + axs[-1,0].get_position().y0) / 2,
            "bottom": axs[-1,0].get_position().y0
        }
        
    def row(self, loc="center top", xshift = 0, yshift = 0):
        'return the coordinates of each row by the speficied loc.'
        x,y = loc.split(' ')
        print([(self.x[x] + xshift, ax.get_position().y1+yshift) for ax in axs[0,:]])
        return ((self.x[x] + xshift, ax.get_position().y1+yshift) for ax in axs[0,:])
        

if __name__ == "__main__":
    fig, axs = plt.subplots(2,2)
    af = AxesFormatter(fig, axs)
    af.text_per_row("$T_z$ font", loc="center top", yshift=0.1, text_option= {
        'ha':'center', 'va':'center'
    },)
    