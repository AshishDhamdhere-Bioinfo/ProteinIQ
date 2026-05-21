import os
import json
import uuid
import sqlite3
from flask import Flask, render_template, request, jsonify, send_file, g
from werkzeug.utils import secure_filename
from utils.protein_analyzer import ProteinAnalyzer
from utils.report_generator import generate_pdf_report

app = Flask(__name__)
app.config['SECRET_KEY'] = 'proteinsecret2024'
app.config['UPLOAD_FOLDER'] = 'static/uploads'
app.config['MAX_CONTENT_LENGTH'] = 16 * 1024 * 1024
app.config['DATABASE'] = 'protein_db.sqlite'

ALLOWED_EXTENSIONS = {'fasta', 'fa', 'pdb', 'txt'}

def get_db():
    db = getattr(g, '_database', None)
    if db is None:
        db = g._database = sqlite3.connect(app.config['DATABASE'])
        db.row_factory = sqlite3.Row
    return db

@app.teardown_appcontext
def close_connection(exception):
    db = getattr(g, '_database', None)
    if db is not None:
        db.close()


def init_db():
    with app.app_context():
        db = get_db()
        db.execute('''CREATE TABLE IF NOT EXISTS analyses (
            id TEXT PRIMARY KEY,
            sequence TEXT,
            filename TEXT,
            result TEXT,
            created_at TIMESTAMP DEFAULT CURRENT_TIMESTAMP
        )''')
        db.commit()

def allowed_file(filename):
    return '.' in filename and filename.rsplit('.', 1)[1].lower() in ALLOWED_EXTENSIONS

@app.route('/')
def index():
    return render_template('index.html')

@app.route('/analyze', methods=['POST'])
def analyze():
    sequence = ''
    filename = ''
    file_type = 'fasta'

    if 'file' in request.files and request.files['file'].filename != '':
        file = request.files['file']
        if file and allowed_file(file.filename):
            filename = secure_filename(file.filename)
            filepath = os.path.join(app.config['UPLOAD_FOLDER'], filename)
            file.save(filepath)
            ext = filename.rsplit('.', 1)[1].lower()
            file_type = 'pdb' if ext == 'pdb' else 'fasta'
            with open(filepath, 'r') as f:
                content = f.read()
            if file_type == 'fasta':
                lines = content.strip().split('\n')
                sequence = ''.join(l for l in lines if not l.startswith('>')).upper()
            else:
                sequence = content
    else:
        sequence = request.form.get('sequence', '').strip().upper()
        sequence = ''.join(sequence.split())

    if not sequence:
        return jsonify({'error': 'No sequence provided'}), 400

    analyzer = ProteinAnalyzer(sequence, file_type)
    result = analyzer.full_analysis()

    analysis_id = str(uuid.uuid4())[:8]
    db = get_db()
    db.execute('INSERT INTO analyses (id, sequence, filename, result) VALUES (?, ?, ?, ?)',
               (analysis_id, sequence[:500], filename, json.dumps(result)))
    db.commit()

    result['analysis_id'] = analysis_id
    return jsonify(result)

@app.route('/blast', methods=['POST'])
def blast_search():
    data = request.get_json()
    sequence = data.get('sequence', '')
    if not sequence:
        return jsonify({'error': 'No sequence'}), 400
    analyzer = ProteinAnalyzer(sequence, 'fasta')
    blast_result = analyzer.mock_blast_search()
    return jsonify(blast_result)

@app.route('/download_report/<analysis_id>')
def download_report(analysis_id):
    db = get_db()
    row = db.execute('SELECT * FROM analyses WHERE id = ?', (analysis_id,)).fetchone()
    if not row:
        return jsonify({'error': 'Not found'}), 404
    result = json.loads(row['result'])
    pdf_path = f'static/uploads/report_{analysis_id}.pdf'
    generate_pdf_report(result, row['sequence'], pdf_path)
    return send_file(pdf_path, as_attachment=True, download_name=f'protein_report_{analysis_id}.pdf')

@app.route('/history')
def history():
    db = get_db()
    rows = db.execute('SELECT id, sequence, filename, created_at FROM analyses ORDER BY created_at DESC LIMIT 10').fetchall()
    history = [{'id': r['id'], 'sequence': r['sequence'][:30] + '...', 'filename': r['filename'], 'created_at': r['created_at']} for r in rows]
    return jsonify(history)

if __name__ == '__main__':
    os.makedirs('static/uploads', exist_ok=True)
    init_db()
    app.run(debug=True, port=5000)

    