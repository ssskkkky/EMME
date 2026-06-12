#!/usr/bin/env python3

from __future__ import annotations

import json
import math
import struct
import sys
import tkinter as tk
import tkinter.font as tkfont
from dataclasses import dataclass
from pathlib import Path
from tkinter import filedialog, messagebox, ttk


def safe_complex(value):
    if isinstance(value, list) and len(value) == 2:
        return complex(float(value[0]), float(value[1]))
    return None


def safe_complex_list(values):
    if not isinstance(values, list):
        return []
    parsed = []
    for value in values:
        current = safe_complex(value)
        if current is not None:
            parsed.append(current)
    return parsed


@dataclass
class CaseRecord:
    index: int
    scan_value: float | None
    eigenvalue: complex | None
    eigenvector: list[complex]
    raw: dict


@dataclass
class ScanGroup:
    name: str
    scan_key: str
    scan_values: list[float]
    scan_results: list[CaseRecord]


class ResultDocument:
    def __init__(self, path: Path, payload: dict):
        self.path = path
        self.payload = payload
        self.input = payload.get("input", {})
        self.method = self.input.get("method", "")
        self.groups = self._parse_groups(payload.get("result", {}))

    @classmethod
    def load(cls, path: Path) -> "ResultDocument":
        with path.open("r", encoding="utf-8") as handle:
            payload = json.load(handle)
        return cls(path, payload)

    def _parse_groups(self, result_obj: dict) -> list[ScanGroup]:
        groups = []
        for group_name, group_value in result_obj.items():
            scan_key = group_value.get("scan_key", group_name)
            scan_values = [float(value) for value in group_value.get("scan_values", [])]
            scan_results = []
            for index, record in enumerate(group_value.get("scan_result", [])):
                scan_results.append(
                    CaseRecord(
                        index=index,
                        scan_value=record.get("scan_value"),
                        eigenvalue=safe_complex(record.get("eigenvalue")),
                        eigenvector=safe_complex_list(record.get("eigenvector", [])),
                        raw=record,
                    )
                )
            groups.append(
                ScanGroup(
                    name=group_name,
                    scan_key=scan_key,
                    scan_values=scan_values,
                    scan_results=scan_results,
                )
            )
        return groups


class LinePlot(ttk.Frame):
    COLORS = ("#2563eb", "#dc2626", "#059669", "#7c3aed")

    def __init__(self, master, title: str, height: int = 260):
        super().__init__(master)
        self.title_var = tk.StringVar(value=title)
        ttk.Label(self, textvariable=self.title_var).pack(anchor="w")
        self.canvas = tk.Canvas(self, width=700, height=height, background="white")
        self.canvas.pack(fill="both", expand=True)
        self._empty_message = "No data"

    def set_empty_message(self, message: str):
        self._empty_message = message

    def draw(self, x_values, series, labels=None):
        self.canvas.delete("all")
        width = max(self.canvas.winfo_width(), 700)
        height = max(self.canvas.winfo_height(), 260)
        if not x_values or not series or all(not values for values in series):
            self.canvas.create_text(
                width / 2,
                height / 2,
                text=self._empty_message,
                fill="#666666",
            )
            return

        valid_points = []
        for values in series:
            for x_value, y_value in zip(x_values, values):
                if y_value is None:
                    continue
                if isinstance(y_value, float) and (math.isnan(y_value) or math.isinf(y_value)):
                    continue
                valid_points.append((float(x_value), float(y_value)))

        if not valid_points:
            self.canvas.create_text(
                width / 2,
                height / 2,
                text=self._empty_message,
                fill="#666666",
            )
            return

        min_x = min(point[0] for point in valid_points)
        max_x = max(point[0] for point in valid_points)
        min_y = min(point[1] for point in valid_points)
        max_y = max(point[1] for point in valid_points)

        if math.isclose(min_x, max_x):
            min_x -= 1.0
            max_x += 1.0
        if math.isclose(min_y, max_y):
            pad = 1.0 if math.isclose(min_y, 0.0) else abs(min_y) * 0.1
            min_y -= pad
            max_y += pad

        tick_font = tkfont.nametofont("TkDefaultFont")
        y_tick_labels = [f"{max_y - (max_y - min_y) * tick / 4:.3g}" for tick in range(5)]
        x_tick_labels = [f"{min_x + (max_x - min_x) * tick / 4:.3g}" for tick in range(5)]

        margin_left = max(72, max(tick_font.measure(label) for label in y_tick_labels) + 16)
        margin_right = 24
        margin_top = 18
        margin_bottom = max(42, tick_font.metrics("linespace") + 20)
        plot_w = width - margin_left - margin_right
        plot_h = height - margin_top - margin_bottom
        if plot_w <= 0 or plot_h <= 0:
            return

        self.canvas.create_rectangle(
            margin_left,
            margin_top,
            margin_left + plot_w,
            margin_top + plot_h,
            outline="#bbbbbb",
        )

        for tick in range(5):
            y = margin_top + plot_h * tick / 4
            self.canvas.create_line(margin_left, y, margin_left + plot_w, y, fill="#f0f0f0")
            self.canvas.create_text(margin_left - 8, y, text=y_tick_labels[tick], anchor="e")

        for tick in range(5):
            x = margin_left + plot_w * tick / 4
            self.canvas.create_line(x, margin_top, x, margin_top + plot_h, fill="#f6f6f6")
            self.canvas.create_text(
                x,
                margin_top + plot_h + 12,
                text=x_tick_labels[tick],
                anchor="n",
            )

        def to_canvas(x_value, y_value):
            x = margin_left + (x_value - min_x) / (max_x - min_x) * plot_w
            y = margin_top + (max_y - y_value) / (max_y - min_y) * plot_h
            return x, y

        legend_x = margin_left + 8
        legend_y = margin_top + 8
        for index, values in enumerate(series):
            color = self.COLORS[index % len(self.COLORS)]
            points = []
            for x_value, y_value in zip(x_values, values):
                if y_value is None:
                    continue
                if isinstance(y_value, float) and (math.isnan(y_value) or math.isinf(y_value)):
                    continue
                points.extend(to_canvas(float(x_value), float(y_value)))
            if len(points) >= 4:
                self.canvas.create_line(*points, fill=color, width=2, smooth=False)
            if labels and index < len(labels):
                y = legend_y + index * 18
                self.canvas.create_line(legend_x, y, legend_x + 18, y, fill=color, width=2)
                self.canvas.create_text(legend_x + 24, y, text=labels[index], anchor="w")


class FieldAnimationWindow(tk.Toplevel):
    def __init__(self, master, frames: list[list[complex]], title: str):
        super().__init__(master)
        self.title(title)
        self.geometry("980x720")
        self.frames = frames
        self.current_index = 0
        self.playing = False
        self.after_id = None

        self.index_var = tk.IntVar(value=0)
        self.frame_label_var = tk.StringVar()

        controls = ttk.Frame(self, padding=8)
        controls.pack(fill="x")
        self.play_button = ttk.Button(controls, text="Play", command=self.toggle_play)
        self.play_button.pack(side="left")
        ttk.Button(controls, text="Reset", command=self.reset).pack(side="left", padx=(8, 0))
        ttk.Label(controls, textvariable=self.frame_label_var).pack(side="right")

        self.slider = ttk.Scale(
            self,
            from_=0,
            to=max(len(self.frames) - 1, 0),
            variable=self.index_var,
            command=self.on_slider,
        )
        self.slider.pack(fill="x", padx=8)

        self.plot = LinePlot(self, "Field Evolution", height=560)
        self.plot.pack(fill="both", expand=True, padx=8, pady=(8, 8))

        self.protocol("WM_DELETE_WINDOW", self.close)
        self.draw_frame(0)

    def toggle_play(self):
        self.playing = not self.playing
        self.play_button.configure(text="Pause" if self.playing else "Play")
        if self.playing:
            self.advance()
        elif self.after_id is not None:
            self.after_cancel(self.after_id)
            self.after_id = None

    def reset(self):
        self.index_var.set(0)
        self.draw_frame(0)

    def on_slider(self, _value=None):
        index = int(round(self.index_var.get()))
        self.draw_frame(index)

    def draw_frame(self, index: int):
        if not self.frames:
            self.plot.draw([], [], labels=[])
            self.frame_label_var.set("No frames")
            return
        self.current_index = max(0, min(index, len(self.frames) - 1))
        self.index_var.set(self.current_index)
        frame = self.frames[self.current_index]
        x_values = list(range(len(frame)))
        real_values = [value.real for value in frame]
        imag_values = [value.imag for value in frame]
        abs_values = [abs(value) for value in frame]
        self.plot.title_var.set(f"Field Evolution: frame {self.current_index + 1}/{len(self.frames)}")
        self.plot.draw(x_values, [real_values, imag_values, abs_values], labels=["Re", "Im", "|.|"])
        self.frame_label_var.set(f"Frame {self.current_index + 1} / {len(self.frames)}")

    def advance(self):
        if not self.playing:
            return
        next_index = (self.current_index + 1) % len(self.frames)
        self.draw_frame(next_index)
        self.after_id = self.after(80, self.advance)

    def close(self):
        self.playing = False
        if self.after_id is not None:
            self.after_cancel(self.after_id)
            self.after_id = None
        self.destroy()


class ResultViewer(tk.Tk):
    def __init__(self, initial_path: Path | None = None):
        super().__init__()
        self.title("EMME Result Viewer")
        self.geometry("1280x860")
        self.document = None
        self.current_group = None
        self.current_case = None
        self.history_cache = {}

        self.path_var = tk.StringVar()
        self.summary_var = tk.StringVar(value="Open an output.json file.")

        self._build_layout()
        if initial_path is not None:
            self.load_document(initial_path)

    def _build_layout(self):
        top = ttk.Frame(self, padding=8)
        top.pack(fill="x")
        ttk.Button(top, text="Open Result", command=self.open_document).pack(side="left")
        ttk.Entry(top, textvariable=self.path_var, state="readonly").pack(
            side="left", fill="x", expand=True, padx=(8, 0)
        )

        main = ttk.PanedWindow(self, orient="horizontal")
        main.pack(fill="both", expand=True)

        left = ttk.Frame(main, padding=8)
        right = ttk.Frame(main, padding=8)
        main.add(left, weight=1)
        main.add(right, weight=4)

        ttk.Label(left, text="Scan Groups").pack(anchor="w")
        self.group_list = tk.Listbox(left, exportselection=False, height=8)
        self.group_list.pack(fill="x")
        self.group_list.bind("<<ListboxSelect>>", self.on_group_selected)

        ttk.Label(left, text="Cases", padding=(0, 8, 0, 0)).pack(anchor="w")
        self.case_list = tk.Listbox(left, exportselection=False)
        self.case_list.pack(fill="both", expand=True)
        self.case_list.bind("<<ListboxSelect>>", self.on_case_selected)

        ttk.Label(right, textvariable=self.summary_var, wraplength=900, justify="left").pack(
            anchor="w", fill="x"
        )

        actions = ttk.Frame(right)
        actions.pack(fill="x", pady=(8, 0))
        self.animate_button = ttk.Button(
            actions,
            text="Animate Field Evolution",
            command=self.open_animation,
            state="disabled",
        )
        self.animate_button.pack(side="left")

        self.scan_plot = LinePlot(right, "Scan Eigenvalues")
        self.scan_plot.pack(fill="both", expand=True, pady=(8, 8))

        self.vector_plot = LinePlot(right, "Eigenvector / Field")
        self.vector_plot.pack(fill="both", expand=True, pady=(0, 8))

        self.history_plot = LinePlot(right, "PIC Field History")
        self.history_plot.set_empty_message("No PIC field-history data available")
        self.history_plot.pack(fill="both", expand=True)

    def open_document(self):
        selected = filedialog.askopenfilename(
            title="Open EMME output.json",
            filetypes=[("JSON files", "*.json"), ("All files", "*")],
        )
        if selected:
            self.load_document(Path(selected))

    def load_document(self, path: Path):
        try:
            self.document = ResultDocument.load(path)
        except Exception as exc:
            messagebox.showerror("Failed to load file", str(exc))
            return

        self.path_var.set(str(path))
        self.group_list.delete(0, tk.END)
        for group in self.document.groups:
            self.group_list.insert(tk.END, f"{group.name} ({group.scan_key})")
        self.case_list.delete(0, tk.END)
        self.current_group = None
        self.current_case = None
        if self.document.groups:
            self.group_list.selection_set(0)
            self.on_group_selected()
        else:
            self.summary_var.set("No result groups found.")

    def on_group_selected(self, _event=None):
        if self.document is None:
            return
        selection = self.group_list.curselection()
        if not selection:
            return
        self.current_group = self.document.groups[selection[0]]
        self.case_list.delete(0, tk.END)
        for case in self.current_group.scan_results:
            label = f"#{case.index}"
            if case.scan_value is not None:
                label += f"  {self.current_group.scan_key}={case.scan_value:.6g}"
            if case.eigenvalue is not None:
                label += f"  ω=({case.eigenvalue.real:.4g},{case.eigenvalue.imag:.4g})"
            elif isinstance(case.raw.get("eigenvalue"), str):
                label += f"  {case.raw.get('eigenvalue')}"
            self.case_list.insert(tk.END, label)
        self.draw_scan_group()
        if self.current_group.scan_results:
            self.case_list.selection_set(0)
            self.on_case_selected()

    def on_case_selected(self, _event=None):
        if self.current_group is None:
            return
        selection = self.case_list.curselection()
        if not selection:
            return
        self.current_case = self.current_group.scan_results[selection[0]]
        self.draw_case()

    def draw_scan_group(self):
        if self.current_group is None:
            return
        x_values = []
        real_values = []
        imag_values = []
        for index, case in enumerate(self.current_group.scan_results):
            x_value = case.scan_value
            if x_value is None:
                if index < len(self.current_group.scan_values):
                    x_value = self.current_group.scan_values[index]
                else:
                    x_value = float(index)
            x_values.append(float(x_value))
            real_values.append(case.eigenvalue.real if case.eigenvalue is not None else None)
            imag_values.append(case.eigenvalue.imag if case.eigenvalue is not None else None)
        self.scan_plot.title_var.set(f"Scan Eigenvalues: {self.current_group.scan_key}")
        self.scan_plot.draw(x_values, [real_values, imag_values], labels=["Re(ω)", "Im(ω)"])

    def draw_case(self):
        case = self.current_case
        if case is None or self.document is None:
            return

        scan_value_text = "n/a" if case.scan_value is None else f"{case.scan_value:.8g}"
        if case.eigenvalue is None:
            eigenvalue_text = str(case.raw.get("eigenvalue", "n/a"))
        else:
            eigenvalue_text = f"({case.eigenvalue.real:.8g}, {case.eigenvalue.imag:.8g})"
        reason = case.raw.get("reason")
        summary = [
            f"File: {self.document.path}",
            f"Method: {self.document.method or 'unknown'}",
            f"Group: {self.current_group.name if self.current_group else 'n/a'}",
            f"Scan key: {self.current_group.scan_key if self.current_group else 'n/a'}",
            f"Scan value: {scan_value_text}",
            f"Eigenvalue: {eigenvalue_text}",
            f"Eigenvector size: {len(case.eigenvector)}",
        ]
        if reason:
            summary.append(f"Reason: {reason}")
        self.summary_var.set("\n".join(summary))

        if case.eigenvector:
            x_values = list(range(len(case.eigenvector)))
            real_values = [value.real for value in case.eigenvector]
            imag_values = [value.imag for value in case.eigenvector]
            abs_values = [abs(value) for value in case.eigenvector]
            self.vector_plot.draw(
                x_values,
                [real_values, imag_values, abs_values],
                labels=["Re", "Im", "|.|"],
            )
        else:
            self.vector_plot.draw([], [], labels=[])

        self.update_animation_button(case)
        self.draw_history(case)

    def get_history_path(self, case: CaseRecord):
        if self.document is None or self.document.method != "PIC":
            return None
        history_path = case.raw.get("eigenMatrix")
        if not history_path or history_path.startswith("Can not open"):
            return None
        resolved = (self.document.path.parent / history_path).resolve()
        if not resolved.exists():
            return None
        return resolved

    def update_animation_button(self, case: CaseRecord):
        history_path = self.get_history_path(case)
        state = "normal" if history_path is not None and case.eigenvector else "disabled"
        self.animate_button.configure(state=state)

    def draw_history(self, case: CaseRecord):
        resolved = self.get_history_path(case)
        if resolved is None:
            self.history_plot.draw([], [], labels=[])
            return
        field_size = len(case.eigenvector)
        if field_size <= 0:
            self.history_plot.draw([], [], labels=[])
            return

        try:
            frame_count, center_real, center_imag, rms = self.read_pic_history(resolved, field_size)
        except Exception:
            self.history_plot.draw([], [], labels=[])
            return

        x_values = list(range(frame_count))
        self.history_plot.draw(
            x_values,
            [center_real, center_imag, rms],
            labels=["center Re", "center Im", "RMS"],
        )

    def open_animation(self):
        case = self.current_case
        if case is None:
            return
        resolved = self.get_history_path(case)
        if resolved is None:
            messagebox.showinfo("No history", "No PIC field history is available for this case.")
            return
        field_size = len(case.eigenvector)
        if field_size <= 0:
            messagebox.showinfo("No field", "This case has no field vector to animate.")
            return

        cache_key = (resolved, field_size)
        frames = self.history_cache.get(cache_key)
        if frames is None:
            try:
                frames = self.read_pic_frames(resolved, field_size)
            except Exception as exc:
                messagebox.showerror("Failed to load history", str(exc))
                return
            self.history_cache[cache_key] = frames

        title = f"Field Evolution: {resolved.name}"
        FieldAnimationWindow(self, frames, title)

    @staticmethod
    def read_pic_history(path: Path, field_size: int):
        item_bytes = 16
        raw = path.read_bytes()
        total_items = len(raw) // item_bytes
        if total_items == 0 or total_items % field_size != 0:
            raise ValueError("Unsupported PIC history size")
        frame_count = total_items // field_size
        center_index = field_size // 2
        center_real = []
        center_imag = []
        rms = []
        offset = 0
        for _ in range(frame_count):
            sum_sq = 0.0
            c_re = 0.0
            c_im = 0.0
            for value_index in range(field_size):
                re_value, im_value = struct.unpack_from("<dd", raw, offset)
                offset += item_bytes
                sum_sq += re_value * re_value + im_value * im_value
                if value_index == center_index:
                    c_re = re_value
                    c_im = im_value
            center_real.append(c_re)
            center_imag.append(c_im)
            rms.append(math.sqrt(sum_sq / field_size))
        return frame_count, center_real, center_imag, rms

    @staticmethod
    def read_pic_frames(path: Path, field_size: int):
        item_bytes = 16
        raw = path.read_bytes()
        total_items = len(raw) // item_bytes
        if total_items == 0 or total_items % field_size != 0:
            raise ValueError("Unsupported PIC history size")
        frame_count = total_items // field_size
        frames = []
        offset = 0
        for _ in range(frame_count):
            frame = []
            for _ in range(field_size):
                re_value, im_value = struct.unpack_from("<dd", raw, offset)
                offset += item_bytes
                frame.append(complex(re_value, im_value))
            frames.append(frame)
        return frames


def main(argv: list[str]) -> int:
    initial_path = Path(argv[1]).resolve() if len(argv) > 1 else None
    app = ResultViewer(initial_path)
    app.mainloop()
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
