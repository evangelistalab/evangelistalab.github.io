// The plots of the page as files: SVG, PDF and PNG.

import { el } from './dom.js';
import { withCopy } from './charts.js';
import { pdf } from './pdf.js';

const STYLES = ['fill', 'fill-opacity', 'stroke', 'stroke-width', 'stroke-dasharray', 'stroke-linejoin', 'opacity', 'font-family', 'font-size', 'font-weight', 'text-anchor'];

const PAGE = { width: 640, height: 320, margin: 8 };    // of a plot in a PDF file, in pixels, on any screen
const THINNER = 0.6;                    // lines there than on the page

// A plot of the page as a file of its own, with the styles that it has here
export function toSvg(node) {
    const { width, height } = node.getBoundingClientRect();
    const copy = node.cloneNode(true);
    const [from, to] = [node, copy].map(root => [root, ...root.querySelectorAll('*')]);
    from.forEach((part, k) => {
        const style = getComputedStyle(part);
        to[k].setAttribute('style', STYLES.map(name => `${name}: ${style.getPropertyValue(name)}`).join('; '));
        for (const name of ['class', 'id', 'data-key']) to[k].removeAttribute(name);
    });
    // What is only there to be clicked
    from.forEach((part, k) => part.classList.contains('qc-near') && to[k].remove());
    for (const [name, value] of Object.entries({ xmlns: 'http://www.w3.org/2000/svg', width, height, viewBox: `0 0 ${width} ${height}` })) copy.setAttribute(name, value);
    return new XMLSerializer().serializeToString(copy);
}

// A color of the page as numbers from 0 to 1, or null if there is nothing to see
function colorOf(text) {
    const [r, g, b, alpha = 1] = (text.match(/[\d.]+/g) ?? []).map(Number);
    return b === undefined || !alpha ? null : [r, g, b].map(v => v / 255);
}

// The shapes of a plot, as pdf wants them
function shapesOf(node) {
    const shapes = [];
    for (const part of node.querySelectorAll('line, polyline, circle, rect, text')) {
        const style = getComputedStyle(part);
        const value = name => Number(part.getAttribute(name));
        const look = { fill: colorOf(style.fill), stroke: colorOf(style.stroke), width: THINNER * parseFloat(style.strokeWidth), dash: (style.strokeDasharray.match(/[\d.]+/g) ?? []).map(Number) };
        const [x, y, w, h] = ['x', 'y', 'width', 'height'].map(value);
        if (part.tagName === 'text') shapes.push({ text: part.textContent, x, y, size: parseFloat(style.fontSize), bold: Number(style.fontWeight) >= 600, anchor: style.textAnchor, fill: look.fill });
        else if (part.tagName === 'circle') shapes.push({ ...look, circle: ['cx', 'cy', 'r'].map(value) });
        else if (part.tagName === 'rect') shapes.push({ ...look, points: [[x, y], [x + w, y], [x + w, y + h], [x, y + h]], closed: true });
        else if (part.tagName === 'line') shapes.push({ ...look, fill: null, points: [['x1', 'y1'], ['x2', 'y2']].map(ends => ends.map(value)) });
        else shapes.push({ ...look, points: part.getAttribute('points').split(' ').map(p => p.split(',').map(Number)) });
    }
    return shapes;
}

// What a plot is, such as 'Infrared spectrum'
export function titleOf(node) {
    const title = node.getAttribute('aria-label').replace('Calculated ', '').split(' at every ')[0];
    return `${title[0].toUpperCase()}${title.slice(1)}`;
}

// On a white background, larger than on the screen
export async function toPng(node, scale = 3) {
    const { width, height } = node.getBoundingClientRect();
    const picture = new Image();
    picture.src = URL.createObjectURL(new Blob([toSvg(node)], { type: 'image/svg+xml' }));
    await picture.decode();
    URL.revokeObjectURL(picture.src);
    const canvas = el('canvas', { width: Math.round(scale * width), height: Math.round(scale * height) });
    const context = canvas.getContext('2d');
    context.fillStyle = '#ffffff';
    context.fillRect(0, 0, canvas.width, canvas.height);
    context.drawImage(picture, 0, 0, canvas.width, canvas.height);
    return new Promise(resolve => { canvas.toBlob(resolve, 'image/png'); });
}

export const toPdf = (node, title) => withCopy(node, PAGE, copy => pdf(shapesOf(copy), { ...PAGE, title }));
