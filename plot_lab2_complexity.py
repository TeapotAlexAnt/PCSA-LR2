import matplotlib.pyplot as plt


def generate_complexity_chart(out_png="lab2_fig2_complexity.png"):
    plt.rcParams["font.family"] = "DejaVu Sans"
    fig, ax = plt.subplots(figsize=(7.6, 3.6), dpi=220)

    # Замеры CPU OpenMP из ЛР № 1 (h = 10 мм и h = 1,5 мм)
    w_cpu = [8.875e6, 9.861e10]
    s_cpu4 = [0.22, 2.88]
    s_cpu8 = [0.07, 3.85]

    ax.plot(
        w_cpu, s_cpu8, "--o", color="#D95F02", linewidth=1.6, markersize=5.5,
        label="CPU OpenMP (8 потоков, ЛР № 1)",
    )
    ax.plot(
        w_cpu, s_cpu4, "--s", color="#7570B3", linewidth=1.4, markersize=5.0,
        label="CPU OpenMP (4 потока, ЛР № 1)",
    )

    # Замеры GPU Tesla T4 из lab2.ipynb (h = 1,5 мм):
    # Неявный GPU: W = 1.631e7, S = 1.59
    # Явный GPU базовый (FP64): W = 9.859e10, S = 2.34
    # Явный GPU оптим. (FP32 + Shared + Graph): W = 9.859e10, S = 3.49
    ax.plot(
        [1.631e7, 9.859e10], [1.59, 3.49], "-", color="#1B9E77", linewidth=2.2,
        label="GPU Tesla T4 (оптим. явный / неявный)",
    )
    ax.scatter([1.631e7], [1.59], color="#1B9E77", s=65, zorder=5)
    ax.scatter([9.859e10], [3.49], color="#1B9E77", s=75, zorder=5)
    ax.scatter(
        [9.859e10], [2.34], color="#2B6CB0", marker="^", s=70, zorder=5,
        label="GPU Tesla T4 (базовый явный, FP64)",
    )

    # Порог ускорения S = 1
    ax.axhline(1.0, color="#888888", linestyle=":", linewidth=1.1)
    ax.text(1.1e7, 1.07, "Порог ускорения (S = 1)", fontsize=8, color="#555555")

    # Порог изоэффективности W_изо (E = 0.5) = 1.032e12
    w_iso = 1.032e12
    ax.axvline(w_iso, color="#C53030", linestyle="-.", linewidth=1.3)
    ax.text(
        w_iso * 0.88, 2.75, "W_изо (E = 50%)\n1,03·10¹²", fontsize=8,
        color="#C53030", ha="right",
        bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#C53030", alpha=0.88),
    )

    # Подписи точек
    ax.annotate(
        "Неявный GPU\n1,59×", xy=(1.631e7, 1.59), xytext=(2.8e7, 1.85),
        fontsize=8, fontweight="bold", color="#1B9E77",
        arrowprops=dict(arrowstyle="->", color="#1B9E77", lw=0.9),
    )
    ax.annotate(
        "CUDA базовый\n2,34×", xy=(9.859e10, 2.34), xytext=(1.5e10, 2.02),
        fontsize=8, fontweight="bold", color="#2B6CB0",
        arrowprops=dict(arrowstyle="->", color="#2B6CB0", lw=0.9),
    )
    ax.annotate(
        "CUDA оптим.\n3,49×", xy=(9.859e10, 3.49), xytext=(1.1e10, 3.55),
        fontsize=8, fontweight="bold", color="#1B9E77",
        arrowprops=dict(arrowstyle="->", color="#1B9E77", lw=0.9),
    )
    ax.annotate(
        "CPU 8 п.\n3,85×", xy=(9.861e10, 3.85), xytext=(1.7e11, 3.85),
        fontsize=7.8, color="#D95F02", va="center",
    )

    ax.set_xscale("log")
    ax.set_xlim(5e6, 2.5e12)
    ax.set_ylim(0, 4.35)
    ax.set_xlabel("Вычислительная сложность задачи W, узло-шагов (лог. шкала)", fontsize=9.5)
    ax.set_ylabel("Ускорение S = T₁ / T", fontsize=9.5)
    ax.set_title(
        "Зависимость ускорения от сложности задачи W (GPU Tesla T4 и CPU OpenMP)",
        fontsize=10, fontweight="bold", pad=8,
    )
    ax.grid(True, which="major", linestyle="--", alpha=0.35)
    ax.legend(loc="upper left", fontsize=7.8, framealpha=0.92)
    fig.tight_layout()
    fig.savefig(out_png, dpi=220)
    plt.close(fig)


if __name__ == "__main__":
    generate_complexity_chart()