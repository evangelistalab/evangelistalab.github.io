// Drawings as PDF files that stay sharp at any size, with text that can be selected and edited.
// They use the fonts that every program for PDF files has, Helvetica and Symbol, so there is
// nothing to load or to embed. PDF 32000-1:2008, chapters 7 to 9.

// Widths of the characters from the space to ~, in thousandths of the size of the font
const REGULAR = [
    278, 278, 355, 556, 556, 889, 667, 222, 333, 333, 389, 584, 278, 333, 278, 278, 556, 556, 556, 556, 556, 556,
    556, 556, 556, 556, 278, 278, 584, 584, 584, 556, 1015, 667, 667, 722, 722, 667, 611, 778, 722, 278, 500, 667,
    556, 833, 722, 778, 667, 778, 722, 667, 611, 722, 667, 944, 667, 667, 611, 278, 278, 278, 469, 556, 222, 556,
    556, 500, 556, 556, 278, 556, 556, 222, 222, 500, 222, 833, 556, 556, 556, 556, 333, 500, 278, 556, 500, 722,
    500, 500, 500, 334, 260, 334, 584,
];
const BOLD = [
    278, 333, 474, 556, 556, 889, 722, 278, 333, 333, 389, 584, 278, 333, 278, 278, 556, 556, 556, 556, 556, 556,
    556, 556, 556, 556, 333, 333, 584, 584, 584, 611, 975, 722, 722, 722, 722, 667, 611, 778, 722, 278, 556, 722,
    611, 833, 722, 778, 667, 778, 722, 667, 611, 722, 667, 944, 667, 667, 611, 333, 278, 333, 584, 556, 278, 556,
    611, 556, 611, 556, 333, 611, 611, 278, 278, 556, 278, 889, 611, 611, 611, 611, 389, 556, 333, 611, 556, 778,
    556, 556, 500, 389, 280, 389, 584,
];
// Others: the code in the encoding of Windows, and the widths in both fonts
const LATIN = { '·': [183, 278, 278], '–': [150, 556, 556], '×': [215, 584, 584], '°': [176, 400, 400], 'Å': [197, 667, 722] };
// and those of Symbol, with one width
const SYMBOL = {
    'α': [97, 631], 'β': [98, 549], 'δ': [100, 494], 'Δ': [68, 612], 'ε': [101, 439], 'λ': [108, 549], 'μ': [109, 576], 'ν': [110, 521], 'π': [112, 549], 'σ': [115, 603], 'Ω': [87, 768], 'ω': [119, 686], '√': [214, 549], '−': [45, 549], '→': [174, 987],
};
const RAISED = { '⁰': '0', '¹': '1', '²': '2', '³': '3', '⁴': '4', '⁵': '5', '⁶': '6', '⁷': '7', '⁸': '8', '⁹': '9', '⁻': '−', '⁺': '+' };
const LOWERED = Object.fromEntries(Array.from('₀₁₂₃₄₅₆₇₈₉', (c, k) => [c, String(k)]));
const SMALL = { scale: 0.66, up: 0.34, down: -0.14 };          // of raised and lowered characters

const POINTS = 0.75;                    // for a pixel
const n = v => String(+v.toFixed(3));

// Pieces of a text with one font, size and height each: [{ font, codes, scale, rise }], and the width of all for size 1
function setText(text, bold) {
    const pieces = [];
    let width = 0;
    for (const character of text.normalize('NFC')) {
        const small = RAISED[character] ?? LOWERED[character];
        const c = small ?? character;
        const [scale, rise] = small ? [SMALL.scale, RAISED[character] ? SMALL.up : SMALL.down] : [1, 0];
        const code = c.charCodeAt(0);
        let [font, value, size] = [bold ? 'F2' : 'F1', 63, 556];                // ? if there is none
        if (SYMBOL[c]) [font, value, size] = ['F3', ...SYMBOL[c]];
        else if (LATIN[c]) [value, size] = [LATIN[c][0], LATIN[c][bold ? 2 : 1]];
        else if (code >= 32 && code < 127) [value, size] = [code, (bold ? BOLD : REGULAR)[code - 32]];
        width += scale * size / 1000;
        const last = pieces.at(-1);
        if (last?.font === font && last.rise === rise) last.codes.push(value);
        else pieces.push({ font, codes: [value], scale, rise });
    }
    return { pieces, width };
}

// A string of bytes, with those that are not letters as octal numbers
const quote = codes => `(${codes.map(c => (c < 32 || c > 126 || c === 40 || c === 41 || c === 92 ? `\\${c.toString(8).padStart(3, '0')}` : String.fromCharCode(c))).join('')})`;
// Any text, for what the file tells about itself
const wide = text => `<FEFF${Array.from({ length: text.length }, (_, k) => text.charCodeAt(k).toString(16).padStart(4, '0')).join('').toUpperCase()}>`;

// Shapes are, in pixels from the top left corner, with colors [r, g, b] from 0 to 1 or null:
//   { points: [[x, y], ...], closed, fill, stroke, width, dash },
//   { circle: [x, y, r], fill, stroke, width }, or
//   { text, x, y, size, bold, anchor: 'start', 'middle' or 'end', fill }.
// margin: empty space around them. Returns the file as a string, with one byte for each character
export function pdf(shapes, { width, height, margin = 0, title = '' }) {
    const content = [`${POINTS} 0 0 ${-POINTS} ${n(POINTS * margin)} ${n(POINTS * (height + margin))} cm`, '1 j'];
    const to = ([x, y]) => `${n(x)} ${n(y)}`;
    for (const shape of shapes) {
        const { fill = null, stroke = null } = shape;
        if (!fill && !stroke) continue;
        const set = ['q'];
        if (fill) set.push(`${fill.map(n).join(' ')} rg`);
        if (shape.text !== undefined) {
            const { pieces, width: all } = setText(shape.text, shape.bold);
            const x = shape.x - { start: 0, middle: all / 2, end: all }[shape.anchor ?? 'start'] * shape.size;
            // Text is upright where the y axis goes up
            set.push('BT', `1 0 0 -1 ${n(x)} ${n(shape.y)} Tm`);
            for (const { font, codes, scale, rise } of pieces) set.push(`/${font} ${n(scale * shape.size)} Tf ${n(rise * shape.size)} Ts ${quote(codes)} Tj`);
            content.push(...set, 'ET', 'Q');
            continue;
        }
        if (stroke) set.push(`${stroke.map(n).join(' ')} RG ${n(shape.width ?? 1)} w`);
        if (stroke && shape.dash?.length) set.push(`[${shape.dash.map(n).join(' ')}] 0 d`);
        if (shape.circle) {
            const [x, y, r] = shape.circle;
            const k = 0.5522848 * r;                    // of four Bézier curves
            set.push(`${to([x + r, y])} m`, ...[[1, 0, 0, 1], [0, 1, -1, 0], [-1, 0, 0, -1], [0, -1, 1, 0]].map(([a, b, c, d]) => (
                `${to([x + a * r + c * k, y + b * r + d * k])} ${to([x + c * r + a * k, y + d * r + b * k])} ${to([x + c * r, y + d * r])} c`)), 'h');
        } else {
            set.push(shape.points.map((p, k) => `${to(p)} ${k ? 'l' : 'm'}`).join('\n'), ...(shape.closed ? ['h'] : []));
        }
        content.push(...set, fill && stroke ? 'B' : fill ? 'f' : 'S', 'Q');
    }
    const stream = content.join('\n');
    const font = (name, encoding = '') => `<< /Type /Font /Subtype /Type1 /BaseFont /${name}${encoding} >>`;
    const objects = [
        '<< /Type /Catalog /Pages 2 0 R >>',
        '<< /Type /Pages /Kids [3 0 R] /Count 1 >>',
        `<< /Type /Page /Parent 2 0 R /MediaBox [0 0 ${n(POINTS * (width + 2 * margin))} ${n(POINTS * (height + 2 * margin))}] /Contents 4 0 R /Resources << /Font << /F1 5 0 R /F2 6 0 R /F3 7 0 R >> >> >>`,
        `<< /Length ${stream.length} >>\nstream\n${stream}\nendstream`,
        font('Helvetica', ' /Encoding /WinAnsiEncoding'), font('Helvetica-Bold', ' /Encoding /WinAnsiEncoding'), font('Symbol'),
        `<< /Title ${wide(title)} /Creator (Evangelista Lab SCF app) >>`,
    ];
    let file = '%PDF-1.4\n';
    const starts = objects.map((object, k) => {
        const at = file.length;
        file += `${k + 1} 0 obj\n${object}\nendobj\n`;
        return at;
    });
    const table = file.length;
    return `${file}xref\n0 ${objects.length + 1}\n0000000000 65535 f \n${starts.map(at => `${String(at).padStart(10, '0')} 00000 n \n`).join('')}`
        + `trailer\n<< /Size ${objects.length + 1} /Root 1 0 R /Info 8 0 R >>\nstartxref\n${table}\n%%EOF\n`;
}
